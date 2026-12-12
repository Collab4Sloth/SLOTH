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

3D views (optional):
  --vti micro.vti      VTK image (numpy only) with, at each voxel, the grain, the distance to the
                       nearest grain boundary and the signed distance to the bubbles (negative
                       inside) with their phase: in ParaView, a contour of "boundary_distance" at
                       a small value gives the grain boundaries, a contour of "bubble_distance" at
                       0 the bubbles; set their opacity, clip by a plane...
  --render view.png    3D view with transparent grain boundaries and bubbles, rendered off screen
                       with PyVista (only needed for this option).
  --voxels N           voxels along x for --vti and --render (default 128).

Required: numpy (and matplotlib for the slices); PyVista only for --render.
"""
import argparse

import numpy as np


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


def voxel_fields(seeds, weights, grains, bubbles, origin, length, periodic, nx):
    """Grain, distance to the nearest grain boundary and signed distance to the bubbles (with the
    phase of the nearest bubble) at the centres of the voxels of the box (3D)."""
    n = [nx, max(1, int(round(nx * length[1] / length[0]))),
         max(1, int(round(nx * length[2] / length[0])))]
    spacing = length / np.array(n)
    axes = [origin[k] + (np.arange(n[k]) + 0.5) * spacing[k] for k in range(3)]
    zz, yy, xx = np.meshgrid(axes[2], axes[1], axes[0], indexing="ij")  # x fastest (VTK order)
    points = np.stack([xx.ravel(), yy.ravel(), zz.ravel()], axis=1)

    # Seed of smallest power (the cell)
    best = np.full(points.shape[0], np.inf)
    owner = np.zeros(points.shape[0], dtype=int)
    for i, (s, w) in enumerate(zip(seeds, weights)):
        d = minimum_image(points - s, length, periodic)
        power = np.einsum("ij,ij->i", d, d) - w
        closer = power < best
        best[closer] = power[closer]
        owner[closer] = i
    # Distance to the nearest plane of equal power with a seed of another grain
    own = seeds[owner]
    boundary = np.full(points.shape[0], np.inf)
    for j, (s, w) in enumerate(zip(seeds, weights)):
        other = grains[owner] != grains[j]
        if not np.any(other):
            continue
        d = minimum_image(points[other] - s, length, periodic)
        power = np.einsum("ij,ij->i", d, d) - w
        t = minimum_image(s - own[other], length, periodic)
        norm = np.linalg.norm(t, axis=1)
        valid = norm > 0.
        candidate = np.full(norm.shape, np.inf)
        candidate[valid] = (power[valid] - best[other][valid]) / (2. * norm[valid])
        boundary[other] = np.minimum(boundary[other], candidate)

    bubble = np.full(points.shape[0], np.inf)
    phase = np.full(points.shape[0], -1, dtype=np.int32)
    if bubbles is not None:
        centers, radii, phases = bubbles
        for c, r, ph in zip(centers, radii, phases):
            d = minimum_image(points - c, length, periodic)
            distance = np.sqrt(np.einsum("ij,ij->i", d, d)) - r
            closer = distance < bubble
            bubble[closer] = distance[closer]
            phase[closer] = ph
    big = 10. * float(np.max(length))
    fields = {"grain": grains[owner].astype(np.int32),
              "boundary_distance": np.minimum(boundary, big),
              "bubble_distance": np.minimum(bubble, big),
              "bubble_phase": phase}
    return n, spacing, fields


def write_vti(path, n, origin, spacing, fields):
    """VTK XML image, point data at the voxel centres, raw appended binary (no dependency)."""
    types = {np.dtype(np.float64): "Float64", np.dtype(np.int32): "Int32"}
    arrays, offset, blocks = [], 0, []
    for name, values in fields.items():
        data = np.ascontiguousarray(values)
        arrays.append(f'      <DataArray type="{types[data.dtype]}" Name="{name}" '
                      f'format="appended" offset="{offset}"/>')
        raw = data.tobytes()
        blocks.append(np.uint64(len(raw)).tobytes() + raw)
        offset += 8 + len(raw)
    corner = [origin[k] + 0.5 * spacing[k] for k in range(3)]
    extent = f"0 {n[0] - 1} 0 {n[1] - 1} 0 {n[2] - 1}"
    header = ('<?xml version="1.0"?>\n'
              '<VTKFile type="ImageData" version="1.0" byte_order="LittleEndian" '
              'header_type="UInt64">\n'
              f'  <ImageData WholeExtent="{extent}" '
              f'Origin="{corner[0]} {corner[1]} {corner[2]}" '
              f'Spacing="{spacing[0]} {spacing[1]} {spacing[2]}">\n'
              f'  <Piece Extent="{extent}">\n'
              '    <PointData>\n' + "\n".join(arrays) + '\n    </PointData>\n'
              '  </Piece>\n  </ImageData>\n  <AppendedData encoding="raw">\n   _')
    with open(path, "wb") as stream:
        stream.write(header.encode())
        for block in blocks:
            stream.write(block)
        stream.write(b"\n  </AppendedData>\n</VTKFile>\n")
    print(f"{path} written")


def render(path, n, origin, spacing, fields, boundary_width):
    """3D view: transparent grain boundaries, bubbles coloured by phase (PyVista, off screen)."""
    try:
        import pyvista as pv
    except ImportError:
        raise SystemExit("--render needs PyVista (pip install pyvista); --vti needs only numpy")
    grid = pv.ImageData(dimensions=n, spacing=spacing,
                        origin=[origin[k] + 0.5 * spacing[k] for k in range(3)])
    for name, values in fields.items():
        grid.point_data[name] = values
    plotter = pv.Plotter(off_screen=True, window_size=(1200, 900))
    plotter.add_mesh(grid.outline(), color="black")
    boundaries = grid.contour([boundary_width], scalars="boundary_distance")
    if boundaries.n_points:
        plotter.add_mesh(boundaries, color="lightsteelblue", opacity=0.25, smooth_shading=True)
    if np.any(fields["bubble_phase"] >= 0):
        bubbles = grid.contour([0.], scalars="bubble_distance")
        if bubbles.n_points:
            plotter.add_mesh(bubbles, scalars="bubble_phase", cmap="Set1", opacity=0.9,
                             show_scalar_bar=False, smooth_shading=True)
    plotter.view_isometric()
    plotter.screenshot(path)
    print(f"{path} written")


def plot_slice(ax, z, dim, seeds, radii, grains, bubbles, origin, length, periodic, nx):
    """Grains, boundaries, seeds and bubbles of the plane z (2D: the box)."""
    from matplotlib.patches import Circle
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
        for (cx, cy), rb in zip(*in_slice(*bubbles[:2])):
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
    parser.add_argument("-o", "--output", default=None,
                        help="slices (default microstructure.png if no 3D output is asked)")
    parser.add_argument("--vti", default=None, help="VTK image of the fields (3D)")
    parser.add_argument("--render", default=None, help="3D view rendered with PyVista (3D)")
    parser.add_argument("--voxels", type=int, default=128, help="voxels along x (3D outputs)")
    parser.add_argument("--boundary-width", type=float, default=None,
                        help="contour value of the boundary distance for --render "
                             "(default: one voxel)")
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
                   np.array([float(row[dim]) for row in rows]),
                   np.array([int(row[dim + 1]) if len(row) > dim + 1 else 0 for row in rows]))

    if (args.vti or args.render) and dim != 3:
        raise SystemExit("--vti and --render: 3D only (--box Lx Ly Lz)")
    if args.vti or args.render:
        n, spacing, fields = voxel_fields(seeds, radii ** 2, grains, bubbles, origin, length,
                                          periodic, args.voxels)
        if args.vti:
            write_vti(args.vti, n, origin, spacing, fields)
        if args.render:
            width = spacing[0] if args.boundary_width is None else args.boundary_width
            render(args.render, n, origin, spacing, fields, width)
        if args.output is None:
            return
    output = args.output or "microstructure.png"

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    slices = [None]
    if dim == 3:
        slices = [origin[2] + 0.5 * length[2]] if args.slice is None else args.slice
    width = 8 if len(slices) == 1 else 5
    fig, axes = plt.subplots(1, len(slices), squeeze=False,
                             figsize=(width * len(slices), width * length[1] / length[0]))
    for ax, z in zip(axes[0], slices):
        plot_slice(ax, z, dim, seeds, radii, grains, bubbles, origin, length, periodic,
                   args.resolution)
    fig.savefig(output, dpi=150, bbox_inches="tight")
    print(f"{output} written")


if __name__ == "__main__":
    main()
