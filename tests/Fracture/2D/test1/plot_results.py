"""
Surfing test (Hossain et al., 2014): results against linear elastic fracture mechanics.

Usage: python3 plot_results.py [build directory of the test]

The values (K_I, E, nu, a0, y0, v, Gc, lc, k) are read from coefficients.json.
Figure results.png, written in the build directory:
  (a) tip position x_tip(t) against the center of the imposed field a0 + v t,
  (b) energy balance of the steady propagation (Griffith): energy release rate J (domain
      integral on annuli r1 < r < r2 around the tip, r being the distance to the tip, from the
      displacement and the damage) against
      the energy dissipated per unit crack length Gamma = int Gc / (2 lc) (d^2 + lc^2 |grad d|^2)
      dy (across the wake, from the damage),
  (c) lag of the tip behind the center of the imposed field.
"""
import glob
import json
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv

SOURCE_DIR = os.path.dirname(os.path.abspath(__file__))
LX, LY = 30.0, 20.0  # plate (main.cpp)


def constants(class_name):
    """Constants '(name:value)' of a coefficient of coefficients.json"""
    with open(os.path.join(SOURCE_DIR, "coefficients.json")) as f:
        coefs = {c["class_name"]: c for c in json.load(f)}
    pairs = re.findall(r"\((\w+):([^)]+)\)", coefs[class_name]["constants"])
    return {k: float(v) for k, v in pairs if v != "T"}


def lame(young, nu):
    """Lame parameters (lambda, mu) from Young's modulus and Poisson's ratio"""
    return young * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)), young / (2.0 * (1.0 + nu))


class Results:
    """Fields of the ParaView files of a computation, found in any folder of Saves"""

    def __init__(self, saves):
        self.readers = {}
        # Most recent files first: a field is taken from the last computation
        for pvd in sorted(glob.glob(os.path.join(saves, "*", "*.pvd")), key=os.path.getmtime,
                          reverse=True):
            reader = pv.get_reader(pvd)
            reader.set_active_time_value(reader.time_values[-1])
            for name in reader.read().combine().point_data.keys():
                self.readers.setdefault(name, reader)

    def times(self, field):
        return np.array(self.readers[field].time_values)

    def mesh(self, field, time):
        reader = self.readers[field]
        reader.set_active_time_value(time)
        return reader.read().combine()


def j_integral(mesh, tip, rings, lam, mu, k):
    """
    J integral, domain form, plane strain, on rings r1 < r < r2 around the tip:
      J = int (sigma_ij u_i,1 - W delta_1j) q_,j dA, q = 1 inside r1, 0 outside r2,
    stress of the hybrid model sigma = ((1 - d)^2 + k) (lambda tr(eps) I + 2 mu eps)
    """
    mesh = mesh.compute_derivative(scalars="ux", gradient="gux")
    mesh = mesh.compute_derivative(scalars="uy", gradient="guy")
    cells = mesh.point_data_to_cell_data()
    area = mesh.compute_cell_sizes(length=False, volume=False)["Area"]
    xc = mesh.cell_centers().points
    gux, guy = cells["gux"], cells["guy"]
    exx, eyy, exy = gux[:, 0], guy[:, 1], 0.5 * (gux[:, 1] + guy[:, 0])
    g = (1.0 - cells["d"]) ** 2 + k
    tr = exx + eyy
    sxx = g * (lam * tr + 2.0 * mu * exx)
    syy = g * (lam * tr + 2.0 * mu * eyy)
    sxy = g * 2.0 * mu * exy
    w = 0.5 * (sxx * exx + syy * eyy + 2.0 * sxy * exy)
    rx, ry = xc[:, 0] - tip[0], xc[:, 1] - tip[1]
    r = np.hypot(rx, ry)
    values = []
    for r1, r2 in rings:
        ring = (r > r1) & (r < r2)
        qx = -rx[ring] / r[ring] / (r2 - r1)
        qy = -ry[ring] / r[ring] / (r2 - r1)
        integrand = ((sxx[ring] * gux[ring, 0] + sxy[ring] * guy[ring, 0]) * qx
                     + (sxy[ring] * gux[ring, 0] + syy[ring] * guy[ring, 0]) * qy
                     - w[ring] * qx)
        values.append(np.sum(integrand * area[ring]))
    return values


def main():
    build_dir = sys.argv[1] if len(sys.argv) > 1 else "."
    c = constants("SurfingDisplacementX")
    energy = constants("CrackEnergyAT2")
    lc = energy["lc"]
    gc = 2.0 * lc * energy["gcl"]  # gcl = Gc / (2 lc)
    nu = c["nu"]
    mu = lame(c["E0"], nu)[1]
    e_plane = 2.0 * mu * (1.0 + nu) / (1.0 - nu**2)  # E / (1 - nu^2)
    res = Results(os.path.join(build_dir, "Saves"))

    # Tip position: furthest point of the line y = y0 where d >= 0.5
    times = res.times("d")
    tips = []
    for t in times:
        sample = res.mesh("d", t).sample_over_line((0.0, c["y0"], 0.0), (LX, c["y0"], 0.0),
                                                   resolution=4000)
        x, d = sample.points[:, 0], sample["d"]
        tips.append(x[d >= 0.5].max() if (d >= 0.5).any() else np.nan)
    tips = np.array(tips)
    center = c["a0"] + c["v"] * times
    late = times >= 0.5 * times[-1]
    slope = np.polyfit(times[late], tips[late], 1)[0]
    lag = np.mean(center[late] - tips[late])
    print(f"tip velocity (second half) = {slope:.4f} (v = {c['v']}), mean lag = {lag:.3f}")
    g_applied = c["K"] ** 2 / e_plane
    print(f"Gc = {gc:g}, applied G = K_I^2 (1 - nu^2) / E = {g_applied:.4f}")

    fig, ax = plt.subplots(1, 3, figsize=(16, 5))

    a = ax[0]
    a.plot(times, tips, "o", label="SLOTH: $x_{tip}$ ($d\\geq0.5$ on $y=y_0$)")
    a.plot(times, center, "k--", label="center of the imposed field $a_0+vt$")
    a.set_xlabel("$t$")
    a.set_ylabel("$x$")
    a.set_title(f"(a) Tip: velocity {slope:.3f} (v = {c['v']}), lag {lag:.2f}")
    a.legend()

    # Energy release rate around the tip
    lam0, mu0 = lame(constants("Lambda0")["E0"], constants("Lambda0")["nu"])
    k_res = constants("DegradedLambda")["k"]
    rings = [(1.0, 2.0), (2.0, 4.0), (3.0, 6.0)]
    j_values = np.full((len(rings), len(times)), np.nan)
    for it, (t, tip) in enumerate(zip(times, tips)):
        if not np.isfinite(tip) or t == 0.0:
            continue
        mesh = res.mesh("ux", t)
        if "d" not in mesh.point_data:
            mesh["d"] = res.mesh("d", t).sample(mesh)["d"]
        j_values[:, it] = j_integral(mesh, (tip, c["y0"]), rings, lam0, mu0, k_res)
    # Energy dissipated per unit crack length, across the wake (3 behind the tip)
    gammas = np.full(len(times), np.nan)
    for it, (t, tip) in enumerate(zip(times, tips)):
        x_wake = tip - 3.0
        if not np.isfinite(tip) or x_wake < c["a0"] + 1.0:
            continue
        sample = res.mesh("d", t).sample_over_line((x_wake, 0.0, 0.0), (x_wake, LY, 0.0),
                                                   resolution=8000)
        y, d = sample.points[:, 1], sample["d"]
        density = energy["gcl"] * (d**2 + lc**2 * np.gradient(d, y) ** 2)
        gammas[it] = np.sum(0.5 * (density[1:] + density[:-1]) * np.diff(y))
    j_late = np.nanmean(j_values[:, late], axis=1)
    print(f"Gamma (second half) = {np.nanmean(gammas[late]):.4f}")
    print("J (second half): " + ", ".join(f"rings {r1:g}-{r2:g}: {j:.4f}"
                                          for (r1, r2), j in zip(rings, j_late)))

    a = ax[1]
    for (r1, r2), jv in zip(rings, j_values):
        a.plot(times, jv, "o-", ms=3, label=f"SLOTH, $J$ on the annulus ${r1:g}<r<{r2:g}$ around the tip")
    a.plot(times, gammas, "ks--", ms=4,
           label="dissipation $\\Gamma=\\int\\frac{G_c}{2l_c}(d^2+l_c^2|\\nabla d|^2)\\,dy$")
    a.axhline(g_applied, color="0.5", ls=":", label=f"applied $K_I^2(1-\\nu^2)/E={g_applied:.3f}$")
    a.axhline(gc, color="0.5", ls="-.", label=f"$G_c={gc:g}$")
    a.set_xlabel("$t$")
    a.set_ylabel("$J$")
    a.set_title("(b) Energy balance: $J=\\Gamma$ in the steady regime")
    a.legend(fontsize=8)

    a = ax[2]
    a.plot(times, center - tips, "o")
    a.set_xlabel("$t$")
    a.set_ylabel("$a_0+vt-x_{tip}$")
    a.set_title("(c) Lag of the tip: constant in the steady regime")

    fig.tight_layout()
    out = os.path.join(build_dir, "results.png")
    fig.savefig(out, dpi=120)
    print(f"figure: {out}")


if __name__ == "__main__":
    main()
