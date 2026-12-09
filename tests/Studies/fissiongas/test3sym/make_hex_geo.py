#!/usr/bin/env python3
"""Write the cross-section of the four-grain hexagonal half-cell for Gmsh.

The half-cell spans [0, 3a/2] x [0, 2*sqrt(3)*a], where a is the hexagon circumradius.
In lattice coordinates x = m*a/2, y = n*sqrt(3)*a/2 the clip planes are m = 0, 3 and
n = 0, 4. Only the y edges are paired for periodicity; the x edges are symmetry planes.
"""

import argparse
import sys
from pathlib import Path

# Shared honeycomb geometry (tests/Studies/fissiongas/hex_cell.py)
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from hex_cell import build_pieces, build_topology, write_geo_entities  # noqa: E402

# Cell size in lattice units
CELL_M, CELL_N = 3, 4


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
    pieces = build_pieces(args.layout, CELL_M, CELL_N)
    points, lines, surfs = build_topology(pieces)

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
        write_geo_entities(f, points, lines, surfs, a, args.lc)
        for slave, master in periodic:
            f.write(f"Periodic Line {{{slave}}} = {{{master}}} Translate {{0, {ly:.17g}, 0}};\n")
    print(f"{args.out}: {len(surfs)} surfaces, {len(periodic)} periodic line pairs, "
          f"{lx:g} x {ly:g} nm cross-section")


if __name__ == "__main__":
    main()
