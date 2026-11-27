#!/usr/bin/env python3
"""Extrude the Gmsh half-cell cross-section into a tetrahedral mesh for MFEM."""

import argparse
import math
from collections import defaultdict

TET, TRI = 4, 2


def read_msh2(path):
    nodes = {}
    elems = []
    with open(path) as f:
        lines = f.read().splitlines()
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        if s == "$Nodes":
            n = int(lines[i + 1])
            for k in range(n):
                parts = lines[i + 2 + k].split()
                nodes[int(parts[0])] = (float(parts[1]), float(parts[2]), float(parts[3]))
            i += 2 + n
        elif s == "$Elements":
            n = int(lines[i + 1])
            for k in range(n):
                parts = lines[i + 2 + k].split()
                etype, ntags = int(parts[1]), int(parts[2])
                ens = [int(t) for t in parts[3 + ntags:]]
                elems.append((etype, ens))
            i += 2 + n
        else:
            i += 1
    return nodes, elems


def extrude_half_cell(base_nodes, triangles, ly, lz, nz):
    """Split triangular prisms into tets with matching diagonals on the y seam."""
    tol = 1e-8 * ly
    bottom = sorted((i for i, (_, y, _) in base_nodes.items() if abs(y) < tol),
                    key=lambda i: base_nodes[i][0])
    top = sorted((i for i, (_, y, _) in base_nodes.items() if abs(y - ly) < tol),
                 key=lambda i: base_nodes[i][0])
    assert len(bottom) == len(top) and bottom, "unmatched y-periodic nodes in cross-section"
    for a, b in zip(bottom, top):
        assert abs(base_nodes[a][0] - base_nodes[b][0]) < tol, "unmatched y-periodic coordinates"
    y_twins = dict(zip(top, bottom))

    stride = max(base_nodes) + 1
    nodes = {i + k * stride: (x, y, k * lz / nz) for k in range(nz + 1)
             for i, (x, y, _) in base_nodes.items()}
    tets = []
    for triangle in triangles:
        # Sort using the same node identities on either side of the periodic seam.
        a, b, c = sorted(triangle, key=lambda i: y_twins.get(i, i))
        ax, ay, _ = base_nodes[a]
        bx, by, _ = base_nodes[b]
        cx, cy, _ = base_nodes[c]
        reverse = (bx - ax) * (cy - ay) < (by - ay) * (cx - ax)
        for k in range(nz):
            low, high = k * stride, (k + 1) * stride
            for t in ((a + low, b + low, c + low, c + high),
                      (a + low, b + low, c + high, b + high),
                      (a + low, a + high, b + high, c + high)):
                tets.append((t[0], t[1], t[3], t[2]) if reverse else t)
    return nodes, tets


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", default="hex_sym_raw.msh")
    ap.add_argument("--out", default="hex_sym.msh")
    ap.add_argument("--a", type=float, default=346.4101615137755, help="hexagon circumradius in nm")
    ap.add_argument("--layout", choices=["corner", "center"], default="center",
                    help="honeycomb layout, must match make_hex_geo.py")
    ap.add_argument("--lz", type=float, default=280., help="half-cell extrusion length in nm")
    ap.add_argument("--nz", type=int, default=7, help="number of half-cell extrusion layers")
    args = ap.parse_args()

    a = args.a
    if not math.isfinite(args.lz) or args.lz <= 0 or args.nz < 3:
        ap.error("extrusion requires positive --lz and at least three --nz layers")
    nodes, elems = read_msh2(args.inp)
    triangles = [n for kind, n in elems if kind == TRI]
    assert triangles and all(kind != TET for kind, _ in elems), "expected a 2D triangle mesh"
    lx, ly, lz = 1.5 * a, 2 * math.sqrt(3) * a, args.lz
    x, y, _ = zip(*nodes.values())
    assert math.isclose(max(x), lx, rel_tol=1e-6) and math.isclose(max(y), ly, rel_tol=1e-6), \
        f"mesh extent {max(x)} x {max(y)} does not match the half-cell of a = {a}"
    tol = 1e-9 * max(lx, ly, lz)
    nodes, tets_raw = extrude_half_cell(nodes, triangles, ly, lz, args.nz)

    # ---- grain lookup: nearest hexagon center (honeycomb = Voronoi diagram of the centers)
    off = (3, 2) if args.layout == "center" else (0, 0)
    centers = []
    for i in range(-3, 4):
        for j in range(-3, 4):
            cm, cn = off[0] + 3 * i, off[1] + 2 * j + i % 2
            cx, cy = cm * a / 2, cn * math.sqrt(3) * a / 2
            centers.append((cx, cy, (i % 2) + 2 * (j % 2) + 1))

    def grain_of(x, y):
        best, bg = None, None
        for cx, cy, g in centers:
            d = (x - cx) ** 2 + (y - cy) ** 2
            if best is None or d < best:
                best, bg = d, g
        assert best < (1.01 * a) ** 2, f"point ({x},{y}) not inside any hexagon"
        return bg

    tets = []  # (grain_tag, [4 node ids])
    for tet in tets_raw:
        cx = sum(nodes[t][0] for t in tet) / 4
        cy = sum(nodes[t][1] for t in tet) / 4
        tets.append((grain_of(cx, cy), tet))

    # ---- boundary triangles: all 3 nodes on one box face
    def on_box_face(tri):
        for axis, val in ((0, 0.0), (0, lx), (1, 0.0), (1, ly), (2, 0.0), (2, lz)):
            if all(abs(nodes[t][axis] - val) < tol for t in tri):
                return True
        return False

    # Every tet face has at most two owners; single-owned faces lie on the box.
    face_count = defaultdict(int)
    for _, tet in tets:
        for f in ((tet[1], tet[2], tet[3]), (tet[0], tet[2], tet[3]),
                  (tet[0], tet[1], tet[3]), (tet[0], tet[1], tet[2])):
            face_count[tuple(sorted(f))] += 1
    assert all(c <= 2 for c in face_count.values()), "non-conformal 3D mesh"
    c1_faces = {f for f, c in face_count.items() if c == 1}
    assert all(on_box_face(t) for t in c1_faces), "unmatched internal faces"
    # The y/z seams become interior; only x symmetry faces are written as boundaries.
    btris = [t for t in sorted(c1_faces)
             if any(all(abs(nodes[n][0] - x_face) < tol for n in t) for x_face in (0., lx))]

    # ---- $Periodic blocks (written AFTER $Elements, as gmsh does: MFEM 4.9's v2 reader
    # applies the slave->master mapping to the elements read so far and marks the mesh curved,
    # keeping the slave coordinates in the Nodes field so wrapping elements keep the right
    # geometry): pair opposite box faces in y and z by nearest-neighbour coordinates.
    ptol = 1e-6 * max(lx, ly, lz)

    blocks = []
    for axis, length in ((1, ly), (2, lz)):
        master = [nid for nid, p in nodes.items() if abs(p[axis]) < tol]
        slave = [nid for nid, p in nodes.items() if abs(p[axis] - length) < tol]
        assert len(master) == len(slave), \
            f"axis {axis}: {len(slave)} slaves vs {len(master)} masters"
        used = set()
        pairs = []
        for s in slave:
            ps = nodes[s]
            best, bm = None, None
            for m in master:
                if m in used:
                    continue
                pm = nodes[m]
                d = sum((ps[k] - pm[k]) ** 2 for k in range(3) if k != axis)
                if best is None or d < best:
                    best, bm = d, m
            assert best < ptol ** 2, f"no periodic master for slave node {s} on axis {axis}"
            used.add(bm)
            pairs.append((s, bm))
        node_map = dict(pairs)
        master_nodes = set(master)
        master_faces = {f for f in c1_faces if all(n in master_nodes for n in f)}
        slave_faces = {tuple(sorted(node_map[n] for n in f))
                       for f in c1_faces if all(n in node_map for n in f)}
        assert slave_faces == master_faces, f"opposite triangulations differ on axis {axis}"
        tx = (0, ly, 0) if axis == 1 else (0, 0, lz)
        blocks.append((pairs, tx))
        print(f"axis {axis}: {len(pairs)} periodic node pairs")

    # ---- write hex.msh (gmsh 2.2 ASCII; $Periodic last, after $Elements)
    boundary_tag = 1
    with open(args.out, "w") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        f.write("$PhysicalNames\n5\n")
        for g in (1, 2, 3, 4):
            f.write(f'3 {g} "grain_{g}"\n')
        f.write(f'2 {boundary_tag} "symmetry"\n')
        f.write("$EndPhysicalNames\n")
        f.write(f"$Nodes\n{len(nodes)}\n")
        for nid in sorted(nodes):
            x, y, z = nodes[nid]
            f.write(f"{nid} {x:.17g} {y:.17g} {z:.17g}\n")
        f.write("$EndNodes\n")
        f.write(f"$Elements\n{len(tets) + len(btris)}\n")
        eid = 0
        for g, tet in tets:
            eid += 1
            f.write(f"{eid} {TET} 2 {g} 1 {' '.join(map(str, tet))}\n")
        for t in btris:
            eid += 1
            f.write(f"{eid} {TRI} 2 {boundary_tag} 1 {' '.join(map(str, t))}\n")
        f.write("$EndElements\n")
        f.write(f"$Periodic\n{len(blocks)}\n")
        for bi, (pairs, (tx, ty, tz)) in enumerate(blocks):
            f.write(f"2 {20 + bi} {bi + 1}\n")
            f.write(f"Affine 1 0 0 {tx:.17g} 0 1 0 {ty:.17g} 0 0 1 {tz:.17g} 0 0 0 1\n")
            f.write(f"{len(pairs)}\n")
            for s, m in pairs:
                f.write(f"{s} {m}\n")
        f.write("$EndPeriodic\n")

    per_grain = defaultdict(int)
    for g, _ in tets:
        per_grain[g] += 1
    print(f"{args.out}: {len(nodes)} nodes, {len(tets)} tets "
          f"(per grain: {dict(sorted(per_grain.items()))}), {len(btris)} boundary triangles, "
          f"box {lx:g} x {ly:g} x {lz:g} nm, $Periodic in y/z")


if __name__ == "__main__":
    main()
