"""
Dihedral angle of the particle on the grain boundary of test0 (Aagesen et al., Phys. Rev. E 98,
023309 (2018), Sec. III.A): order parameters eta_a (particle), eta_b1 and eta_b2 (the two grains).

The interface between phases i and j is the line eta_i = eta_j where the third order parameter is
minority; the triple points are eta_a = eta_b1 = eta_b2. The tangent of each interface at a triple
point is given by a circle fitted on the interface between core x width and 0.45 x (distance
between the triple points) from the triple point (diffuse core of the junction excluded). The
default width, sqrt(8 kappa / m) with kappa = m = 1, is an estimate of the equilibrium interface
width; the particle of test0 (r = 10) leaves a narrow fitting window, hence core = 1.5 (3 in
test7, where the lens is large compared with the interface). The reading of the VTU files,
the interfaces and the tangents are those of CahnHilliard/2D/test7/lens_postprocessing.py.

Measurement of the paper (Sec. III.A), with h_a = eta_a^2 / sum eta^2: thickness S along the
vertical line through the center (edges at h_a = 1/2), length L along the horizontal line through
the center (edges at h_a = 1/3, i.e. h_b = 2/3), phi = 4 arctan(S / L) (two spherical caps), with
an uncertainty from L uncertain by half the width of the beta1-beta2 boundary. The paper obtains
131.6 +- 6.3 deg for 135 deg.

Equilibrium (Young): theta_i = pi - alpha_i, alpha_i angle of the Neumann triangle opposite to
sigma_jk, i.e. sin(theta_1) / sigma_23 = sin(theta_2) / sigma_13 = sin(theta_3) / sigma_12 (checked
on the measured angles, as in CahnHilliard/2D/test7). By default the interface energies come from
the model parameters: sigma = g(gamma) sqrt(kappa m) (Eq. 47 of the paper), g obtained by inverting
the fit of Eq. 49, gamma = (-5.288 g^8 - 0.09364 g^6 + 9.965 g^4 - 8.183 g^2 + 2.007)^-1. The
dihedral angle of Eq. 58, cos(phi_an / 2) = sigma_bb / (2 sigma_ab), is then 135 deg for
gamma_ab = 4.5, gamma_bb = 1.5 (angles in the grains: 112.5 deg).

Reads <folder>/<name>.pvd (ParaView output of SLOTH, VTU files in base64 binary format). Only numpy
and matplotlib are required.

Usage: python3 dihedral_angle.py [-f Saves/Morphology] [--width 2.83] [--core 1.5]
          [--gamma 4.5 1.5 | --sigma S12 S13 S23] [--every 1] [--center 20 20]
          [--gb-width 2.83]
Outputs (current directory): dihedral_angle.csv, dihedral_angle.png
"""
import base64
import glob
import math
import os
import sys
import xml.etree.ElementTree as ET
from argparse import ArgumentParser

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

FIELDS = ("eta_a", "eta_b1", "eta_b2")  # phases 1 (particle), 2 and 3 (grains)

VTK_TYPES = {"Float64": np.float64, "Float32": np.float32, "Int32": np.int32, "Int64": np.int64,
             "UInt8": np.uint8, "UInt32": np.uint32, "UInt64": np.uint64}


# -----------------------------------------------------------------------------
# Reading of the VTU files (binary inline format: base64 header, then base64 data)
# -----------------------------------------------------------------------------
def decode_array(text, vtk_type, header_type=np.uint32):
    """Decode a DataArray in binary format (uncompressed): header (number of bytes) and data,
    encoded separately or together in base64."""
    text = "".join(text.split())
    hsize = np.dtype(header_type).itemsize
    hlen = 4 * math.ceil(hsize / 3)  # length of the base64 encoding of the header alone
    dtype = VTK_TYPES[vtk_type]
    head = base64.b64decode(text[:hlen])
    nbytes = int(np.frombuffer(head[:hsize], dtype=header_type)[0])
    data = base64.b64decode(text[hlen:])
    if len(data) < nbytes:  # header and data encoded together
        raw = base64.b64decode(text)
        data = raw[hsize:hsize + nbytes]
    return np.frombuffer(data[:nbytes], dtype=dtype)


def read_vtu(path, fields):
    """Points, cells (first 4 nodes: corners of the quadrilaterals) and point fields."""
    root = ET.parse(path).getroot()
    header_type = VTK_TYPES.get(root.get("header_type", "UInt32"), np.uint32)
    piece = root.find(".//Piece")
    arrays = {}
    for da in piece.iter("DataArray"):
        name = da.get("Name") or ""
        arrays[name if name else "Points"] = decode_array(da.text or "", da.get("type"),
                                                           header_type)
    points = arrays["Points"].reshape(-1, 3)[:, :2]
    offsets = arrays["offsets"].astype(np.int64)
    conn = arrays["connectivity"].astype(np.int64)
    starts = np.concatenate(([0], offsets[:-1]))
    cells = np.stack([conn[starts + k] for k in range(4)], axis=1)
    return points, cells, {f: arrays[f] for f in fields}


def read_pvd(pvd):
    """List of (time, directory of the cycle) of the ParaView collection."""
    root = ET.parse(pvd).getroot()
    base = os.path.dirname(pvd)
    out = []
    for ds in root.iter("DataSet"):
        out.append((float(ds.get("timestep")), os.path.dirname(os.path.join(base, ds.get("file")))))
    return sorted(out)


def read_cycle(directory):
    """All the pieces (MPI ranks) of a cycle, merged."""
    pts, cells, fields, shift = [], [], {f: [] for f in FIELDS}, 0
    for path in sorted(glob.glob(os.path.join(directory, "proc*.vtu"))):
        p, c, f = read_vtu(path, fields.keys())
        pts.append(p)
        cells.append(c + shift)
        for k in fields:
            fields[k].append(f[k])
        shift += len(p)
    return np.vstack(pts), np.vstack(cells), {k: np.concatenate(v) for k, v in fields.items()}


# -----------------------------------------------------------------------------
# Interfaces eta_i = eta_j and triple points
# -----------------------------------------------------------------------------
def iso_segments(points, cells, g, others):
    """Segments of the line g = 0 (marching squares on the quadrilaterals, linear on the edges).
    others: values interpolated at the ends of the segments. Returns (n, 2, 2) and (n, 2, k)."""
    segs, vals = [], []
    edges = ((0, 1), (1, 2), (2, 3), (3, 0))
    for cell in cells:
        gc = g[cell]
        cut = []
        for a, b in edges:
            ga, gb = gc[a], gc[b]
            if (ga > 0) != (gb > 0):
                s = ga / (ga - gb)
                ia, ib = cell[a], cell[b]
                cut.append((points[ia] + s * (points[ib] - points[ia]),
                            others[ia] + s * (others[ib] - others[ia])))
        if len(cut) == 2:
            segs.append([cut[0][0], cut[1][0]])
            vals.append([cut[0][1], cut[1][1]])
        elif len(cut) == 4:  # saddle: two segments
            segs += [[cut[0][0], cut[1][0]], [cut[2][0], cut[3][0]]]
            vals += [[cut[0][1], cut[1][1]], [cut[2][1], cut[3][1]]]
    return np.array(segs), np.array(vals)


def interface(points, cells, c, i, j):
    """Points of the interface c_i = c_j where the third phase k is minority (c_k < c_i), and the
    points where c_k = c_i on this line (triple points)."""
    k = 3 - i - j
    segs, vals = iso_segments(points, cells, c[i] - c[j], np.stack([c[i], c[k]], axis=1))
    if len(segs) == 0:
        return np.zeros((0, 2)), np.zeros((0, 2))
    h = vals[:, :, 1] - vals[:, :, 0]  # c_k - c_i at the ends of the segments
    triple = []
    for seg, hs in zip(segs, h):
        if (hs[0] > 0) != (hs[1] > 0):
            s = hs[0] / (hs[0] - hs[1])
            triple.append(seg[0] + s * (seg[1] - seg[0]))
    mid = 0.5 * (segs[:, 0] + segs[:, 1])
    hmid = 0.5 * (h[:, 0] + h[:, 1])
    return mid[hmid < 0], np.array(triple).reshape(-1, 2)


def fit_circle(p):
    """Algebraic (Kasa) circle fit: centre, radius (None if the points are aligned)."""
    A = np.column_stack([2 * p[:, 0], 2 * p[:, 1], np.ones(len(p))])
    b = (p ** 2).sum(axis=1)
    sol, *_ = np.linalg.lstsq(A, b, rcond=None)
    centre = sol[:2]
    r2 = sol[2] + centre @ centre
    if r2 <= 0 or not np.isfinite(r2):
        return None, None
    return centre, math.sqrt(r2)


def tangent(points, triple, rmin, rmax):
    """Unit tangent of an interface at the triple point, oriented away from it: circle fitted on
    the points at a distance in [rmin, rmax] (straight line if the circle is too large)."""
    d = np.linalg.norm(points - triple, axis=1)
    p = points[(d > rmin) & (d < rmax)]
    if len(p) < 3:
        return None
    away = p.mean(axis=0) - triple
    # Aligned points (straight interface, as the grain boundary of test0): the algebraic circle fit
    # is ill-conditioned there and may return a spurious circle, so it is not used.
    _, spread, directions = np.linalg.svd(p - p.mean(axis=0))
    aligned = spread[1] < 1.e-3 * spread[0]
    centre, radius = (None, None) if aligned else fit_circle(p)
    if centre is None or radius > 50 * rmax:
        # straight line: principal direction of the points
        u = directions[0]
    else:
        r = triple - centre
        u = np.array([-r[1], r[0]])
    u = u / np.linalg.norm(u)
    return u if u @ away > 0 else -u


def angle(u, v):
    return math.degrees(math.acos(max(-1.0, min(1.0, float(u @ v)))))


def young_angles(s12, s13, s23):
    """Angles theta_i (in phase i) at the triple point: theta_i = pi - alpha_i, alpha_i angle of
    the Neumann triangle opposite to the side sigma_jk."""
    a1 = math.acos((s12 ** 2 + s13 ** 2 - s23 ** 2) / (2 * s12 * s13))
    a2 = math.acos((s12 ** 2 + s23 ** 2 - s13 ** 2) / (2 * s12 * s23))
    a3 = math.acos((s13 ** 2 + s23 ** 2 - s12 ** 2) / (2 * s13 * s23))
    return [math.degrees(math.pi - a) for a in (a1, a2, a3)]


# -----------------------------------------------------------------------------
def measure(points, cells, c, width, core=1.5):
    """Triple points and dihedral angles at one time (theta_i: angle in phase i)."""
    out = {}
    g12, t12 = interface(points, cells, c, 0, 1)
    g13, t13 = interface(points, cells, c, 0, 2)
    g23, t23 = interface(points, cells, c, 1, 2)
    found = [t for t in (t12, t13, t23) if len(t)]
    if not found:
        return out
    triples = np.vstack(found)
    if len(triples) < 2:
        return out
    # The two triple points: estimates split along their direction of largest spread (vertical
    # for the vertical grain boundary of test0), then averaged
    centred = triples - triples.mean(axis=0)
    axis = np.linalg.svd(centred)[2][0]
    proj = centred @ axis
    sides = [triples[proj < 0].mean(axis=0), triples[proj >= 0].mean(axis=0)]
    distance = float(np.linalg.norm(sides[1] - sides[0]))
    out["distance"] = distance
    rmin, rmax = core * width, 0.45 * distance
    if rmin >= rmax:
        return out  # fitting window empty: decrease --core or --width
    angles = []
    for P in sides:
        t = {key: tangent(g, P, rmin, rmax) for key, g in (("12", g12), ("13", g13), ("23", g23))}
        if any(v is None for v in t.values()):
            continue
        angles.append([angle(t["12"], t["13"]), angle(t["12"], t["23"]), angle(t["13"], t["23"])])
    if angles:
        a = np.mean(angles, axis=0)
        out.update({"theta1": a[0], "theta2": a[1], "theta3": a[2]})
    return out


def gamma_of_g(g):
    """Fit of Eq. 49 of the paper: gamma as a function of g."""
    return 1. / (-5.288 * g ** 8 - 0.09364 * g ** 6 + 9.965 * g ** 4 - 8.183 * g ** 2 + 2.007)


def g_of_gamma(gamma, low=0.1, high=0.75):
    """Inverse of Eq. 49 (bisection; gamma(g) increases on [0.1, 0.75], i.e. gamma in about
    [0.25, 50])."""
    for _ in range(200):
        mid = 0.5 * (low + high)
        if gamma_of_g(mid) < gamma:
            low = mid
        else:
            high = mid
    return 0.5 * (low + high)


def line_crossings(points, values, axis, center, level):
    """Crossings of values = level closest to the center, on both sides, along the mesh line
    through the center parallel to the axis (0: x, 1: y). None if not found."""
    other = 1 - axis
    on_line = np.abs(points[:, other] - center[other]) < 1.e-8 * (1. + abs(center[other]))
    s, unique = np.unique(points[on_line, axis], return_index=True)  # duplicated nodes of the ranks
    v = values[on_line][unique] - level
    if len(s) < 2:
        return None, None
    c = int(np.argmin(np.abs(s - center[axis])))
    found = []
    for step, stop in ((-1, -1), (1, len(s))):
        crossing = None
        for k in range(c, stop - step, step):
            if (v[k] > 0) != (v[k + step] > 0):
                crossing = s[k] + v[k] / (v[k] - v[k + step]) * (s[k + step] - s[k])
                break
        found.append(crossing)
    return found[0], found[1]


def paper_angle(points, c, center, gb_width):
    """phi = 4 arctan(S / L) of the paper, and its uncertainty (L +- gb_width / 2)."""
    h_a = c[0] ** 2 / (c[0] ** 2 + c[1] ** 2 + c[2] ** 2)
    bottom, top = line_crossings(points, h_a, 1, center, 0.5)
    left, right = line_crossings(points, h_a, 0, center, 1. / 3.)
    if None in (bottom, top, left, right):
        return {}
    S, L = top - bottom, right - left
    phi = lambda length: math.degrees(4 * math.atan(S / length))  # noqa: E731
    return {"S": S, "L": L, "phi_paper": phi(L),
            "dphi_paper": 0.5 * abs(phi(L - 0.5 * gb_width) - phi(L + 0.5 * gb_width))}


def main():
    parser = ArgumentParser(description="Dihedral angle of the particle of test0")
    parser.add_argument("-f", "--folder", default="Saves/Morphology")
    parser.add_argument("--width", type=float, default=math.sqrt(8.),
                        help="interface width (estimate)")
    parser.add_argument("--core", type=float, default=1.5,
                        help="radius of the excluded junction core, in interface widths")
    parser.add_argument("--gamma", type=float, nargs=2, default=[4.5, 1.5],
                        metavar=("G_AB", "G_BB"),
                        help="gamma of the particle-grain and grain-grain interfaces (Eqs. 47, 49)")
    parser.add_argument("--sigma", type=float, nargs=3, default=None,
                        metavar=("S12", "S13", "S23"),
                        help="interface energies (1: particle, 2 and 3: grains); overrides --gamma")
    parser.add_argument("--every", type=int, default=1, help="process one cycle out of n")
    parser.add_argument("--center", type=float, nargs=2, default=[20., 20.], metavar=("X", "Y"),
                        help="center of the particle (lines of the measurement of the paper)")
    parser.add_argument("--gb-width", type=float, default=math.sqrt(8.),
                        help="width of the beta1-beta2 boundary (uncertainty of the paper)")
    args = parser.parse_args()
    if args.sigma is None:
        # sqrt(kappa m) cancels in the angles: sigma = g(gamma)
        g_ab, g_bb = g_of_gamma(args.gamma[0]), g_of_gamma(args.gamma[1])
        s12, s13, s23 = g_ab, g_ab, g_bb
        print(f"g({args.gamma[0]}) = {g_ab:.5f}, g({args.gamma[1]}) = {g_bb:.5f} (Eq. 49)")
    else:
        s12, s13, s23 = args.sigma

    pvd = glob.glob(os.path.join(args.folder, "*.pvd"))
    if not pvd:
        print(f"No .pvd file in {args.folder}")
        return 1
    rows = []
    for time, directory in read_pvd(pvd[0])[::args.every]:
        points, cells, f = read_cycle(directory)
        c = [f[k] for k in FIELDS]
        m = measure(points, cells, c, args.width, args.core)
        m.update(paper_angle(points, c, np.array(args.center), args.gb_width))
        m["time"] = time
        rows.append(m)
        print(f"t = {time:8.4f}  " + "  ".join(f"{k} = {v:.4g}" for k, v in m.items()
                                               if k != "time"))

    theta_y = young_angles(s12, s13, s23)
    # Eq. 58 (symmetric particle-grain interfaces): cos(phi_an / 2) = sigma_23 / (2 sigma_12)
    phi_an = 2. * math.degrees(math.acos(s23 / (2. * s12))) if s12 == s13 else theta_y[0]
    print(f"Dihedral angle of Eq. 58: phi_an = {phi_an:.2f} deg")
    ratio_y = math.sin(math.radians(theta_y[0])) / s23
    opposite = (s23, s13, s12)  # sigma_jk opposite to theta_i
    keys = ["time", "distance", "theta1", "theta2", "theta3", "S", "L", "phi_paper", "dphi_paper"]
    with open("dihedral_angle.csv", "w", encoding="utf-8") as out:
        out.write(",".join(keys) + "\n")
        for r in rows:
            out.write(",".join(f"{r.get(k, float('nan')):.8g}" for k in keys) + "\n")

    t = np.array([r["time"] for r in rows])
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for i, name in enumerate(("theta1", "theta2", "theta3")):
        theta = np.array([r.get(name, np.nan) for r in rows])
        ax[0].plot(t, theta, "o-", color=f"C{i}", label=f"$\\theta_{i + 1}$ ({FIELDS[i]})")
        ax[0].axhline(theta_y[i], color=f"C{i}", ls="--")
        ax[1].plot(t, np.sin(np.radians(theta)) / opposite[i], "o-", color=f"C{i}",
                   label=f"$\\sin\\theta_{i + 1} / \\sigma$")
    ax[1].axhline(ratio_y, color="k", ls="--", label="Young")
    phi_paper = np.array([r.get("phi_paper", np.nan) for r in rows])
    ax[0].errorbar(t, phi_paper, yerr=[r.get("dphi_paper", np.nan) for r in rows], fmt="s",
                   color="k", label=r"$4\arctan(S/L)$ (paper)")
    ax[0].set_xlabel("t")
    ax[0].set_ylabel("dihedral angle (degrees)")
    ax[0].legend()
    ax[1].set_xlabel("t")
    ax[1].set_ylabel(r"$\sin\theta_i / \sigma_{jk}$")
    ax[1].legend()
    fig.tight_layout()
    fig.savefig("dihedral_angle.png")

    last = rows[-1]
    print("\nFinal time t = {:.4g} (dashed lines: Young)".format(last["time"]))
    print("  angle    measured   Young")
    for i, name in enumerate(("theta1", "theta2", "theta3")):
        print(f"  {name}   {last.get(name, float('nan')):8.2f}   {theta_y[i]:8.2f}   ({FIELDS[i]})")
    if "phi_paper" in last:
        print(f"  4 arctan(S/L) = {last['phi_paper']:.2f} +- {last['dphi_paper']:.2f}"
              f"   {theta_y[0]:8.2f}   (S = {last['S']:.3f}, L = {last['L']:.3f})")
    print("  sum      {:8.2f}   360.00".format(
        sum(last.get(n, float("nan")) for n in ("theta1", "theta2", "theta3"))))
    for i, name in enumerate(("theta1", "theta2", "theta3")):
        ratio = math.sin(math.radians(last.get(name, float("nan")))) / opposite[i]
        print(f"  sin({name})/sigma = {ratio:.4f}   (Young: {ratio_y:.4f})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
