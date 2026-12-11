#!/usr/bin/env python3
"""
Plot of a tessellation written by Tessellation<DIM>::write (PreProcessing/Microstructure.hpp).

The seed file has one seed per line, "x y [z] radius grain" (lines starting with '#' skipped).
Each pixel takes the grain of the seed of smallest power |x - s|^2 - r^2 (Laguerre; Voronoi when
all the radii are zero), with the minimum image in the periodic directions: unlike
scipy.spatial.Voronoi, Laguerre weights and periodic boxes are drawn as SLOTH computes them.
The grain boundaries are drawn where neighbouring pixels belong to different grains, the seeds
as dots (circles of radius r for Laguerre), and optional bubbles ("x y [z] radius" per line) as
circles. In 3D, the plot is the slice z = --slice (default: middle of the box); the seeds and
bubbles drawn are those cut by the slice.

Usage:
  python3 plot_microstructure.py seeds.txt --box Lx Ly [Lz] [--origin x0 y0 [z0]]
         [--non-periodic 0 1 2] [--bubbles bubbles.txt] [--slice z [z ...]] [--resolution 600]
         [-o microstructure.png]

In 3D, several values of --slice give one panel per slice.

Only numpy and matplotlib are required.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Circle  # noqa: E402


def read_columns(path, min_columns):
    """Rows of numbers of a text file (comments and empty lines skipped)."""
    rows = []
    with open(path) as stream:
        for number, line in enumerate(stream, start=1):
            line = line.split("#", 1)[0].replace(",", " ").strip()
            if not line:
                continue
            values = [float(v) for v in line.split()]
            if len(values) < min_columns:
                raise SystemExit(f"{path}, line {number}: {min_columns} columns expected")
            rows.append(values)
    if not rows:
        raise SystemExit(f"{path}: no data")
    return rows


def minimum_image(d, length, periodic):
    """Differences brought back to [-L/2, L/2] in the periodic directions (last axis)."""
    d = d.copy()
    for k in range(d.shape[-1]):
        if periodic[k]:
            d[..., k] -= length[k] * np.round(d[..., k] / length[k])
    return d


def grain_map(points, seeds, weights, grains, length, periodic):
    """Grain of the seed of smallest power at each point (points: (n, dim))."""
    best = np.full(points.shape[0], np.inf)
    owner = np.zeros(points.shape[0], dtype=int)
    for s, w, g in zip(seeds, weights, grains):
        d = minimum_image(points - s, length, periodic)
        power = np.einsum("ij,ij->i", d, d) - w
        closer = power < best
        best[closer] = power[closer]
        owner[closer] = g
    return owner


def plot_slice(ax, z, dim, seeds, radii, grains, bubbles, origin, length, periodic, nx):
    """Grains, boundaries, seeds and bubbles of the plane z (2D: the box)."""
    ny = max(1, int(round(nx * length[1] / length[0])))
    x = origin[0] + (np.arange(nx) + 0.5) * length[0] / nx
    y = origin[1] + (np.arange(ny) + 0.5) * length[1] / ny
    xx, yy = np.meshgrid(x, y)
    columns = [xx.ravel(), yy.ravel()]
    if dim == 3:
        columns.append(np.full(xx.size, z))
    points = np.stack(columns, axis=1)
    owner = grain_map(points, seeds, radii ** 2, grains, length, periodic).reshape(ny, nx)

    # Grain boundaries: pixels whose right or upper neighbour is in another grain
    boundary = np.zeros_like(owner, dtype=bool)
    boundary[:, :-1] |= owner[:, :-1] != owner[:, 1:]
    boundary[:-1, :] |= owner[:-1, :] != owner[1:, :]

    extent = [origin[0], origin[0] + length[0], origin[1], origin[1] + length[1]]
    ax.imshow(owner % 20, origin="lower", extent=extent, cmap="tab20", vmin=0, vmax=19,
              interpolation="nearest")
    ax.imshow(np.ma.masked_where(~boundary, boundary), origin="lower", extent=extent,
              cmap="gray_r", vmin=0, vmax=1, interpolation="nearest")

    def in_slice(centers, r):
        """Circles cut by the slice, and their radii in the slice."""
        if dim == 2:
            return centers[:, :2], r
        dz = minimum_image(centers[:, 2:3] - z, length[2:3], periodic[2:3])[:, 0]
        keep = np.abs(dz) < r
        return centers[keep, :2], np.sqrt(np.maximum(r[keep] ** 2 - dz[keep] ** 2, 0.))

    # Periodic images of the circles crossing the box boundary (clipped by the axes)
    shifts = [(i * length[0] if periodic[0] else 0., j * length[1] if periodic[1] else 0.)
              for i in (-1, 0, 1) for j in (-1, 0, 1)]
    shifts = list(dict.fromkeys(shifts))

    if dim == 2:
        ax.plot(seeds[:, 0], seeds[:, 1], "k.", markersize=4)
    if np.any(radii > 0.):
        for (cx, cy), r in zip(*in_slice(seeds, radii)):
            for sx, sy in shifts:
                ax.add_patch(Circle((cx + sx, cy + sy), r, fill=False, color="k", lw=0.5,
                                    ls="--"))
    if bubbles is not None:
        for (cx, cy), rb in zip(*in_slice(*bubbles)):
            for sx, sy in shifts:
                ax.add_patch(Circle((cx + sx, cy + sy), rb, color="w", ec="k", lw=0.5))

    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    ax.set_aspect("equal")
    title = f"{len(seeds)} seeds, {grains.max() + 1} grains"
    if dim == 3:
        title += f", z = {z:g}"
    ax.set_title(title)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("seeds", help="seed file written by Tessellation::write")
    parser.add_argument("--box", type=float, nargs="+", required=True, help="box lengths")
    parser.add_argument("--origin", type=float, nargs="+", default=None, help="box origin")
    parser.add_argument("--non-periodic", type=int, nargs="*", default=[],
                        help="non-periodic directions (0: x, 1: y, 2: z)")
    parser.add_argument("--bubbles", default=None, help="bubble file: x y [z] radius per line")
    parser.add_argument("--slice", type=float, nargs="+", default=None,
                        help="z of the slice(s) (3D, default: middle of the box)")
    parser.add_argument("--resolution", type=int, default=600, help="pixels along x")
    parser.add_argument("-o", "--output", default="microstructure.png")
    args = parser.parse_args()

    dim = len(args.box)
    if dim not in (2, 3):
        raise SystemExit("--box: 2 or 3 lengths expected")
    length = np.array(args.box)
    origin = np.zeros(dim) if args.origin is None else np.array(args.origin)
    if origin.size != dim:
        raise SystemExit("--origin: as many values as --box")
    periodic = [k not in args.non_periodic for k in range(dim)]

    data = read_columns(args.seeds, dim + 1)
    seeds = np.array([[float(v) for v in row[:dim]] for row in data])
    radii = np.array([float(row[dim]) for row in data])
    grains = np.array([int(row[dim + 1]) if len(row) > dim + 1 else i
                       for i, row in enumerate(data)])

    bubbles = None
    if args.bubbles:
        rows = read_columns(args.bubbles, dim + 1)
        bubbles = (np.array([[float(v) for v in row[:dim]] for row in rows]),
                   np.array([float(row[dim]) for row in rows]))

    slices = [None]
    if dim == 3:
        slices = [origin[2] + 0.5 * length[2]] if args.slice is None else args.slice
    width = 8 if len(slices) == 1 else 5
    fig, axes = plt.subplots(1, len(slices), squeeze=False,
                             figsize=(width * len(slices), width * length[1] / length[0]))
    for ax, z in zip(axes[0], slices):
        plot_slice(ax, z, dim, seeds, radii, grains, bubbles, origin, length, periodic,
                   args.resolution)
    fig.savefig(args.output, dpi=150, bbox_inches="tight")
    print(f"{args.output} written")


if __name__ == "__main__":
    main()
