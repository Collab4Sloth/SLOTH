"""
Post-processing of the liquid lens test (three-component Cahn-Hilliard model of Boyer and
Minjeaud, CahnHilliard/2D/test7): evolution in time of

  - the volume of each phase and the constraint c1 + c2 + c3 = 1 (max |c1 + c2 + c3 - 1|),
  - the energy of the system,
  - the dihedral angles at the triple points, compared with the Young relations
        sin(theta_1) / sigma_23 = sin(theta_2) / sigma_13 = sin(theta_3) / sigma_12,
  - the shape of the lens (distance between the triple points, heights of the two caps),
    compared with the equilibrium shape (two circular arcs, area of the lens conserved).

Interfaces: lines c_i = c_j (restricted to c_k < c_i), triple points: c1 = c2 = c3. The tangent
of each interface at a triple point is given by a circle fitted on the interface at a distance
larger than 3 eps from the triple point (diffuse core of the junction excluded).

Reads <folder>/<name>.pvd (ParaView output of SLOTH, VTU files in base64 binary format) and
<folder>/time_specialized.csv. Only numpy and matplotlib are required.

Usage: python3 lens_postprocessing.py [-f Saves/TernaryCahnHilliard] [--eps 0.01]
          [--sigma 1 0.8 1.4] [--every 1]
Outputs (current directory): lens_evolution.csv, lens_volumes.png, lens_energy.png, lens_angles.png, lens_shape.png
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
    pts, cells, fields, shift = [], [], {f: [] for f in ("c1", "c2", "c3")}, 0
    for path in sorted(glob.glob(os.path.join(directory, "proc*.vtu"))):
        p, c, f = read_vtu(path, fields.keys())
        pts.append(p)
        cells.append(c + shift)
        for k in fields:
            fields[k].append(f[k])
        shift += len(p)
    return np.vstack(pts), np.vstack(cells), {k: np.concatenate(v) for k, v in fields.items()}


# -----------------------------------------------------------------------------
# Interfaces c_i = c_j and triple points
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
    centre, radius = fit_circle(p)
    if centre is None or radius > 50 * rmax:
        # straight line: principal direction of the points
        u = np.linalg.svd(p - p.mean(axis=0))[2][0]
    else:
        r = triple - centre
        u = np.array([-r[1], r[0]])
    u = u / np.linalg.norm(u)
    return u if u @ away > 0 else -u


def angle(u, v):
    return math.degrees(math.acos(max(-1.0, min(1.0, float(u @ v)))))


# -----------------------------------------------------------------------------
# Equilibrium (sharp interface): Young angles and shape of the lens
# -----------------------------------------------------------------------------
def young_angles(s12, s13, s23):
    """Angles theta_i (in phase i) at the triple point: theta_i = pi - alpha_i, alpha_i angle of
    the Neumann triangle opposite to the side sigma_jk."""
    a1 = math.acos((s12 ** 2 + s13 ** 2 - s23 ** 2) / (2 * s12 * s13))
    a2 = math.acos((s12 ** 2 + s23 ** 2 - s13 ** 2) / (2 * s12 * s23))
    a3 = math.acos((s13 ** 2 + s23 ** 2 - s12 ** 2) / (2 * s13 * s23))
    return [math.degrees(math.pi - a) for a in (a1, a2, a3)]


def lens_shape(theta, area):
    """Lens of area 'area' made of two circular arcs on a flat interface 1-2 (phase 1 above):
    chord L between the triple points, heights of the upper and lower caps."""
    phi_top = math.pi - math.radians(theta[0])  # angle of the arc 1-3 with the interface 1-2
    phi_bot = math.pi - math.radians(theta[1])

    def cap(phi):  # area of a cap of half-angle phi for a chord of length 1
        r = 1 / (2 * math.sin(phi))
        return r * r * (phi - math.sin(phi) * math.cos(phi))

    L = math.sqrt(area / (cap(phi_top) + cap(phi_bot)))
    return L, 0.5 * L * math.tan(phi_top / 2), 0.5 * L * math.tan(phi_bot / 2)


# -----------------------------------------------------------------------------
def measure(points, cells, c, eps):
    """Constraint, triple points, dihedral angles and shape of the lens at one time."""
    out = {"max_sum_error": float(np.max(np.abs(c[0] + c[1] + c[2] - 1)))}
    g12, t12 = interface(points, cells, c, 0, 1)
    g13, t13 = interface(points, cells, c, 0, 2)
    g23, t23 = interface(points, cells, c, 1, 2)
    triples = np.vstack([t for t in (t12, t13, t23) if len(t)]) if len(t12) + len(t13) + len(
        t23) else np.zeros((0, 2))
    if len(triples) < 2:
        return out
    # Left and right triple points: mean of the estimates of each side of the lens
    xm = np.median(triples[:, 0])
    sides = [triples[triples[:, 0] < xm].mean(axis=0), triples[triples[:, 0] >= xm].mean(axis=0)]
    L = float(np.linalg.norm(sides[1] - sides[0]))
    out["L"] = L
    y_triple = 0.5 * (sides[0][1] + sides[1][1])
    if len(g13):
        out["h_top"] = float(g13[:, 1].max() - y_triple)
    if len(g23):
        out["h_bot"] = float(y_triple - g23[:, 1].min())
    # Dihedral angles at each triple point, then mean
    rmin, rmax = 3 * eps, 0.45 * L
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


def main():
    parser = ArgumentParser(description="Post-processing of the liquid lens test")
    parser.add_argument("-f", "--folder", default="Saves/TernaryCahnHilliard")
    parser.add_argument("--eps", type=float, default=0.01)
    parser.add_argument("--sigma", type=float, nargs=3, default=[1.0, 0.8, 1.4],
                        metavar=("S12", "S13", "S23"))
    parser.add_argument("--every", type=int, default=1, help="process one cycle out of n")
    args = parser.parse_args()
    s12, s13, s23 = args.sigma

    pvd = glob.glob(os.path.join(args.folder, "*.pvd"))
    if not pvd:
        print(f"No .pvd file in {args.folder}")
        return 1
    cycles = read_pvd(pvd[0])[::args.every]

    rows = []
    for time, directory in cycles:
        points, cells, f = read_cycle(directory)
        c = [f["c1"], f["c2"], f["c3"]]
        m = measure(points, cells, c, args.eps)
        m["time"] = time
        rows.append(m)
        print(f"t = {time:8.4f}  " + "  ".join(f"{k} = {v:.4g}" for k, v in m.items()
                                               if k != "time"))

    # Equilibrium: Young angles, shape for the area of the lens (integral of c3)
    theta_y = young_angles(s12, s13, s23)
    csv = os.path.join(args.folder, "time_specialized.csv")
    hist = np.genfromtxt(csv, delimiter=",", names=True) if os.path.exists(csv) else None
    names = hist.dtype.names if hist is not None else ()
    area3 = float(hist[[n for n in names if n.startswith("c3_integral")][0]][0]) \
        if hist is not None else None
    L_y, htop_y, hbot_y = lens_shape(theta_y, area3) if area3 else (None, None, None)
    ratio_y = math.sin(math.radians(theta_y[0])) / s23

    keys = ["time", "max_sum_error", "L", "h_top", "h_bot", "theta1", "theta2", "theta3"]
    with open("lens_evolution.csv", "w", encoding="utf-8") as out:
        out.write(",".join(keys) + "\n")
        for r in rows:
            out.write(",".join(f"{r.get(k, float('nan')):.8g}" for k in keys) + "\n")

    t = np.array([r["time"] for r in rows])
    get = lambda k: np.array([r.get(k, np.nan) for r in rows])  # noqa: E731

    # Volumes of the phases and constraint
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    if hist is not None:
        th = hist[[n for n in names if n.startswith("Time")][0]]
        for i in (1, 2, 3):
            v = hist[[n for n in names if n.startswith(f"c{i}_integral")][0]]
            ax[0].plot(th, v / v[0] - 1, label=f"phase {i}")
        ax[0].set_ylabel("relative variation of the volume")
        ax[0].legend()
    ax[0].set_xlabel("t")
    ax[1].semilogy(t, get("max_sum_error"), "o-")
    ax[1].set_xlabel("t")
    ax[1].set_ylabel("max |c1 + c2 + c3 - 1|")
    fig.tight_layout()
    fig.savefig("lens_volumes.png")

    # Energy: "Density" is the free energy of the system (bulk and gradient terms), "Sigma"
    # twice the energy of the gradient terms (measure of the interfaces)
    if hist is not None:
        dens = [n for n in names if n.startswith("Density")]
        sig = [n for n in names if n.startswith("Sigma")]
        if dens:
            fig, ax = plt.subplots(1, 2, figsize=(11, 4))
            ax[0].plot(th, hist[dens[0]], "k")
            ax[0].set_xlabel("t")
            ax[0].set_ylabel("free energy of the system")
            if sig:
                ax[1].plot(th, hist[sig[0]], "C1")
                ax[1].set_xlabel("t")
                ax[1].set_ylabel("2 x energy of the gradient terms")
            fig.tight_layout()
            fig.savefig("lens_energy.png")
            dE = np.diff(hist[dens[0]])
            print(f"Free energy: max increase between two saved times = {max(dE.max(), 0.):.3e}"
                  " (values saved with 6 significant digits)")

    # Dihedral angles and Young ratios
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for i, (name, s) in enumerate((("theta1", s23), ("theta2", s13), ("theta3", s12))):
        ax[0].plot(t, get(name), "o-", color=f"C{i}", label=f"$\\theta_{i + 1}$")
        ax[0].axhline(theta_y[i], color=f"C{i}", ls="--")
        ax[1].plot(t, np.sin(np.radians(get(name))) / s, "o-", color=f"C{i}",
                   label=f"$\\sin\\theta_{i + 1} / \\sigma$")
    ax[1].axhline(ratio_y, color="k", ls="--", label="Young")
    ax[0].set_xlabel("t")
    ax[0].set_ylabel("dihedral angle (degrees)")
    ax[0].legend()
    ax[1].set_xlabel("t")
    ax[1].set_ylabel(r"$\sin\theta_i / \sigma_{jk}$")
    ax[1].legend()
    fig.tight_layout()
    fig.savefig("lens_angles.png")

    # Shape of the lens
    fig, ax = plt.subplots()
    for i, (name, ref) in enumerate((("L", L_y), ("h_top", htop_y), ("h_bot", hbot_y))):
        ax.plot(t, get(name), "o-", color=f"C{i}", label=name)
        if ref:
            ax.axhline(ref, color=f"C{i}", ls="--")
    ax.set_xlabel("t")
    ax.set_ylabel("length")
    ax.legend()
    fig.tight_layout()
    fig.savefig("lens_shape.png")

    last = rows[-1]
    print("\nFinal time t = {:.4g} (dashed lines: equilibrium)".format(last["time"]))
    print("  angle    measured   Young")
    for i, name in enumerate(("theta1", "theta2", "theta3")):
        print(f"  {name}   {last.get(name, float('nan')):8.2f}   {theta_y[i]:8.2f}")
    print("  sum      {:8.2f}   360.00".format(
        sum(last.get(n, float("nan")) for n in ("theta1", "theta2", "theta3"))))
    for name, s in (("theta1", s23), ("theta2", s13), ("theta3", s12)):
        ratio = math.sin(math.radians(last.get(name, float("nan")))) / s
        print(f"  sin({name})/sigma = {ratio:.4f}   (Young: {ratio_y:.4f})")
    if L_y:
        print(f"  L     = {last.get('L', float('nan')):.4f}   (equilibrium: {L_y:.4f})")
        print(f"  h_top = {last.get('h_top', float('nan')):.4f}   (equilibrium: {htop_y:.4f})")
        print(f"  h_bot = {last.get('h_bot', float('nan')):.4f}   (equilibrium: {hbot_y:.4f})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
