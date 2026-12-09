#!/usr/bin/env python3
"""Shared geometry of the hexagonal cells of test3 (full cell) and test3sym (half cell).

The four-grain honeycomb of Fig. 3 of L.K. Aagesen et al., Comput. Mater. Sci. 161 (2019) 35-45,
is built in an exact integer lattice, x = m*a/2, y = n*sqrt(3)*a/2 (a: hexagon circumradius).
Hexagons are centered at (3i, 2j + i%2) ("corner" layout) or (3 + 3i, 2 + 2j + i%2) ("center"
layout: one full grain in the middle of the box), with grain index g = (i%2) + 2*(j%2) + 1. Each
hexagon of a patch covering the cell is clipped to the cell [0, cell_m] x [0, cell_n]
(Sutherland-Hodgman, exact rational arithmetic), so the pieces tile the cell exactly and opposite
cell edges carry identical segments. The full cell is 6 x 4, the half cell 3 x 4.
"""

from fractions import Fraction

# CCW hexagon vertex offsets in lattice units (x = m*a/2, y = n*sqrt(3)*a/2)
OFFSETS = [(2, 0), (1, 1), (-1, 1), (-2, 0), (-1, -1), (1, -1)]


def clip_halfplane(poly, axis, bound, keep_greater):
    """Sutherland-Hodgman clip of poly (list of (Fraction, Fraction)) against one half-plane."""
    out = []
    for k in range(len(poly)):
        p, q = poly[k], poly[(k + 1) % len(poly)]
        pin = (p[axis] >= bound) if keep_greater else (p[axis] <= bound)
        qin = (q[axis] >= bound) if keep_greater else (q[axis] <= bound)
        if pin:
            out.append(p)
        # A vertex on the clipping plane is already kept by the inside test.
        # Insert only intersections strictly between the edge endpoints.
        if pin != qin and p[axis] != bound and q[axis] != bound:
            t = (bound - p[axis]) / (q[axis] - p[axis])
            other = 1 - axis
            out.append((bound, p[other] + t * (q[other] - p[other])) if axis == 0
                       else (p[other] + t * (q[other] - p[other]), bound))
    return out


def clip_cell(poly, cell_m, cell_n):
    poly = clip_halfplane(poly, 0, Fraction(0), True)
    poly = clip_halfplane(poly, 0, Fraction(cell_m), False)
    poly = clip_halfplane(poly, 1, Fraction(0), True)
    poly = clip_halfplane(poly, 1, Fraction(cell_n), False)
    return poly


def polygon_area(poly):
    s = Fraction(0)
    for k in range(len(poly)):
        p, q = poly[k], poly[(k + 1) % len(poly)]
        s += p[0] * q[1] - q[0] * p[1]
    return s / 2


def grain_of(center, layout):
    off = (3, 2) if layout == "center" else (0, 0)
    i = (center[0] - off[0]) // 3
    parity = i % 2
    j = (center[1] - off[1] - parity) // 2
    return (i % 2) + 2 * (j % 2) + 1  # grain_1..grain_4


def build_pieces(layout, cell_m, cell_n):
    """Clip every hexagon of a patch covering the cell plus a margin; return pieces per grain.

    The patch (no extra periodic shifts, the patch itself contains the images) is large enough
    that the clipped pieces tile the cell exactly once. Checks that the four grains have the same
    area and tile the cell.
    """
    pieces = {g: [] for g in (1, 2, 3, 4)}
    off = (3, 2) if layout == "center" else (0, 0)
    for i in range(-2, 4):
        for j in range(-2, 4):
            center = (off[0] + 3 * i, off[1] + 2 * j + i % 2)
            g = grain_of(center, layout)
            poly = [(center[0] + om, center[1] + on) for om, on in OFFSETS]
            piece = clip_cell(poly, cell_m, cell_n)
            if len(piece) >= 3 and polygon_area(piece) > 0:
                pieces[g].append(piece)

    total = sum(polygon_area(p) for g in pieces for p in pieces[g])
    assert total == cell_m * cell_n, f"area {total} != {cell_m * cell_n}"
    for g in pieces:
        area = sum(polygon_area(p) for p in pieces[g])
        assert area == cell_m * cell_n // 4, f"grain {g} area {area}"
    return pieces


def build_topology(pieces):
    """Points and lines deduplicated by exact lattice coordinates, and one line loop per piece.

    Returns points {(m, n): point id}, lines {(min pid, max pid): (line id, (p, q) canonical)}
    and surfaces [(grain, [signed line ids])].
    """
    points = {}
    lines = {}
    surfs = []
    for g in sorted(pieces):
        for piece in pieces[g]:
            pids = []
            for mn in piece:
                if mn not in points:
                    points[mn] = len(points) + 1
                pids.append(points[mn])
            loop = []
            for k in range(len(pids)):
                p, q = pids[k], pids[(k + 1) % len(pids)]
                key = (min(p, q), max(p, q))
                if key not in lines:
                    lines[key] = (len(lines) + 1, (p, q))
                lid, canon = lines[key]
                loop.append(lid if canon == (p, q) else -lid)
            surfs.append((g, loop))
    return points, lines, surfs


def write_geo_entities(f, points, lines, surfs, a, lc):
    """Write the mesh size, points, lines, line loops and plane surfaces of a Gmsh .geo file."""
    f.write(f"lc = {lc:g};\n")
    for mn, pp in sorted(points.items(), key=lambda kv: kv[1]):
        x, y = float(mn[0]) * a / 2.0, float(mn[1]) * (3 ** 0.5) * a / 2.0
        f.write(f"Point({pp}) = {{{x:.17g}, {y:.17g}, 0, lc}};\n")
    for (_p, _q), (lid, canon) in sorted(lines.items(), key=lambda kv: kv[1][0]):
        f.write(f"Line({lid}) = {{{canon[0]}, {canon[1]}}};\n")
    for sid, (_g, loop) in enumerate(surfs, start=1):
        f.write(f"Line Loop({sid}) = {{{', '.join(str(l) for l in loop)}}};\n")
        f.write(f"Plane Surface({sid}) = {{{sid}}};\n")


def read_msh2(path):
    """Nodes {id: (x, y, z)} and elements [(type, tags, node ids)] of a Gmsh MSH 2.2 file."""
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
                tags = [int(t) for t in parts[3:3 + ntags]]
                ens = [int(t) for t in parts[3 + ntags:]]
                elems.append((etype, tags, ens))
            i += 2 + n
        else:
            i += 1
    return nodes, elems
