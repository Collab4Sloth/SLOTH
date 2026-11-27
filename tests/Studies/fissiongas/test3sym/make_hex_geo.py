#!/usr/bin/env python3
"""Write the cross-section of the four-grain hexagonal half-cell for Gmsh.

The half-cell spans [0, 3a/2] x [0, 2*sqrt(3)*a], where a is the hexagon circumradius.
In lattice coordinates x = m*a/2, y = n*sqrt(3)*a/2 the clip planes are m = 0, 3 and
n = 0, 4. Only the y edges are paired for periodicity; the x edges are symmetry planes.
"""

import argparse
from fractions import Fraction

# CCW hexagon vertex offsets in lattice units (x = m*a/2, y = n*sqrt(3)*a/2)
OFFSETS = [(2, 0), (1, 1), (-1, 1), (-2, 0), (-1, -1), (1, -1)]
# Cell size in lattice units
CELL_M, CELL_N = 3, 4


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


def clip_cell(poly):
    poly = clip_halfplane(poly, 0, Fraction(0), True)
    poly = clip_halfplane(poly, 0, Fraction(CELL_M), False)
    poly = clip_halfplane(poly, 1, Fraction(0), True)
    poly = clip_halfplane(poly, 1, Fraction(CELL_N), False)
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


def build_pieces(layout):
    """Clip every hexagon of a patch covering the cell plus a margin; return pieces per grain.

    The patch (no extra periodic shifts, the patch itself contains the images) is large enough
    that the clipped pieces tile the cell exactly once.
    """
    pieces = {g: [] for g in (1, 2, 3, 4)}
    off = (3, 2) if layout == "center" else (0, 0)
    for i in range(-2, 4):
        for j in range(-2, 4):
            center = (off[0] + 3 * i, off[1] + 2 * j + i % 2)
            g = grain_of(center, layout)
            poly = [(center[0] + om, center[1] + on) for om, on in OFFSETS]
            piece = clip_cell(poly)
            if len(piece) >= 3 and polygon_area(piece) > 0:
                pieces[g].append(piece)
    return pieces


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", type=float, default=346.4101615137755, help="hexagon circumradius in nm")
    ap.add_argument("--lc", type=float, default=40., help="mesh size in nm")
    ap.add_argument("--layout", choices=["corner", "center"], default="center",
                    help="hexagon lattice origin: corner or one grain centered in the box")
    ap.add_argument("--out", default="hex_sym.geo")
    args = ap.parse_args()

    a = args.a
    lx, ly = CELL_M * a / 2, 2 * (3 ** 0.5) * a
    pieces = build_pieces(args.layout)

    # sanity: the pieces tile the cell exactly, 4 grains of equal area
    total = sum(polygon_area(p) for g in pieces for p in pieces[g])
    assert total == CELL_M * CELL_N, f"area {total} != {CELL_M * CELL_N}"
    for g in pieces:
        area = sum(polygon_area(p) for p in pieces[g])
        assert area == CELL_M * CELL_N // 4, f"grain {g} area {area}"

    # points and lines, deduplicated by exact lattice coordinates
    points = {}   # (m, n) -> pid
    lines = {}    # (min pid, max pid) -> (lid, (p, q) canonical)
    pid = lid = 0

    def get_point(mn):
        nonlocal pid
        if mn not in points:
            pid += 1
            points[mn] = pid
        return points[mn]

    def get_line(p, q):
        nonlocal lid
        key = (min(p, q), max(p, q))
        if key not in lines:
            lid += 1
            lines[key] = (lid, (p, q))
        return lines[key]

    surfs = []  # (grain, [signed line ids])
    for g in sorted(pieces):
        for piece in pieces[g]:
            pids = [get_point(mn) for mn in piece]
            loop = []
            for k in range(len(pids)):
                p, q = pids[k], pids[(k + 1) % len(pids)]
                lid_, canon = get_line(p, q)
                loop.append(lid_ if canon == (p, q) else -lid_)
            surfs.append((g, loop))

    # Match each line on y = 0 with its twin on y = Ly.
    pid2mn = {v: k for k, v in points.items()}
    periodic = []
    for (p, q), (lid_, _canon) in lines.items():
        pmn, qmn = pid2mn[p], pid2mn[q]
        if pmn[1] != 0 or qmn[1] != 0:
            continue
        tp, tq = points[(pmn[0], CELL_N)], points[(qmn[0], CELL_N)]
        twin, _ = lines[(min(tp, tq), max(tp, tq))]
        periodic.append((twin, lid_))

    with open(args.out, "w") as f:
        f.write(f"// Half-cell (layout={args.layout}): [0,{lx:g}] x [0,{ly:g}] nm\n")
        f.write(f"lc = {args.lc:g};\n")
        for mn, pp in sorted(points.items(), key=lambda kv: kv[1]):
            x, y = float(mn[0]) * a / 2.0, float(mn[1]) * (3 ** 0.5) * a / 2.0
            f.write(f"Point({pp}) = {{{x:.17g}, {y:.17g}, 0, lc}};\n")
        for (p, q), (lid_, canon) in sorted(lines.items(), key=lambda kv: kv[1][0]):
            f.write(f"Line({lid_}) = {{{canon[0]}, {canon[1]}}};\n")
        sid = 0
        for g, loop in surfs:
            sid += 1
            f.write(f"Line Loop({sid}) = {{{', '.join(str(l) for l in loop)}}};\n")
            f.write(f"Plane Surface({sid}) = {{{sid}}};\n")
        for slave, master in periodic:
            f.write(f"Periodic Line {{{slave}}} = {{{master}}} Translate {{0, {ly:.17g}, 0}};\n")
    print(f"{args.out}: {len(surfs)} surfaces, {len(periodic)} periodic line pairs, "
          f"{lx:g} x {ly:g} nm cross-section")


if __name__ == "__main__":
    main()
