"""
Stress-assisted diffusion around a pore: results against Kirsch and Larche-Cahn.

Usage: python3 plot_results.py [build directory of the test]

The values (R, w, sigma, chi, E, nu) are read from coefficients.json.
Figure results.png, written in the build directory:
  (a) hydrostatic stress along the x and y axes against Kirsch (plane strain),
  (b) ln(c / (1 - c)) - chi sigma_h along the axes at the final time: uniform at equilibrium,
  (c) concentration along the axes against the Larche-Cahn equilibrium, computed with the
      Kirsch stress (constant set by the conservation of the solute),
  (d) approach to equilibrium: max - min of the chemical potential against time.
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
L = 10.0  # quarter of plate [0, L] x [0, L] (main.cpp)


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


def line(mesh, fields, p0, p1, n=1000):
    sample = mesh.sample_over_line(p0, p1, resolution=n)
    valid = sample["vtkValidPointMask"].astype(bool)
    return sample.points[valid], {f: sample[f][valid] for f in fields}


def logistic(z):
    return 1.0 / (1.0 + np.exp(-z))


def main():
    build_dir = sys.argv[1] if len(sys.argv) > 1 else "."
    pore = constants("InitialPore")
    R, w = pore["R"], pore["w"]
    sigma = constants("Traction")["sigma"]
    chi = constants("SoluteEnergy")["chi"]
    lam, mu = lame(constants("DegradedLambda")["E0"], constants("DegradedLambda")["nu"])
    nu = lam / (2.0 * (lam + mu))
    c0 = constants("InitialConcentration")["c0"]
    res = Results(os.path.join(build_dir, "Saves"))

    def kirsch_sh(r, theta):
        """sigma_h = (1 + nu) / 3 (sigma_rr + sigma_tt), plane strain, sharp hole"""
        return (1.0 + nu) / 3.0 * sigma * (1.0 - 2.0 * R**2 / r**2 * np.cos(2.0 * theta))

    t_end = res.times("c")[-1]
    mesh = res.mesh("c", t_end)
    if "sh" not in mesh.point_data:
        mesh["sh"] = res.mesh("sh", t_end).sample(mesh)["sh"]

    # Larche-Cahn equilibrium with the Kirsch stress: c = logistic(m + chi sigma_h), m set by
    # the conservation of the solute (bisection, integral over the plate)
    r_all = np.hypot(mesh.points[:, 0], mesh.points[:, 1])
    th_all = np.arctan2(mesh.points[:, 1], mesh.points[:, 0])
    sh_kirsch = np.where(r_all >= R, kirsch_sh(np.maximum(r_all, R), th_all), 0.0)
    lo, hi = -20.0, 20.0
    for _ in range(60):
        m = 0.5 * (lo + hi)
        mesh["c_lc"] = logistic(m + chi * sh_kirsch)
        total = mesh.integrate_data()["c_lc"][0]
        lo, hi = (m, hi) if total < c0 * L * L else (lo, m)

    axes = {"x axis ($\\theta=0$)": ((0.0, 0.0, 0.0), (L, 0.0, 0.0), 0.0),
            "y axis ($\\theta=\\pi/2$)": ((0.0, 0.0, 0.0), (0.0, L, 0.0), 0.5 * np.pi)}
    fig, ax = plt.subplots(2, 2, figsize=(12, 9))
    colors = ["tab:blue", "tab:red"]
    for (label, (p0, p1, theta)), col in zip(axes.items(), colors):
        pts, f = line(mesh, ("sh", "c", "mu", "c_lc"), p0, p1)
        r = np.hypot(pts[:, 0], pts[:, 1])
        out = r >= R
        ax[0, 0].plot(r, f["sh"], "-", color=col, label=f"SLOTH, {label}")
        ax[0, 0].plot(r[out], kirsch_sh(r[out], theta), "--", color=col, label=f"Kirsch, {label}")
        ax[0, 1].plot(r, np.log(f["c"] / (1.0 - f["c"])) - chi * f["sh"], "-", color=col,
                      label=f"SLOTH, {label}")
        ax[0, 1].plot(r, f["mu"], ":", color=col, label=f"SLOTH $\\mu$, {label}")
        ax[1, 0].plot(r, f["c"], "-", color=col, label=f"SLOTH, {label}")
        ax[1, 0].plot(r[out], f["c_lc"][out], "--", color=col, label=f"Larche-Cahn + Kirsch, {label}")

    for a in (ax[0, 0], ax[0, 1], ax[1, 0]):
        a.axvspan(0.0, R, color="0.9")
        a.axvline(R + 2.0 * w, color="0.6", lw=0.8)
        a.set_xlabel("$r$")
        a.legend(fontsize=8)
    ax[0, 0].set_ylabel("$\\sigma_h$")
    ax[0, 0].set_title("(a) Hydrostatic stress (pore in grey, $r=R+2w$)")
    ax[0, 1].set_ylabel("$\\ln\\frac{c}{1-c}-\\chi\\sigma_h$")
    ax[0, 1].set_title(f"(b) Equilibrium at $t={t_end:g}$: uniform")
    ax[1, 0].set_ylabel("$c$")
    ax[1, 0].set_title(f"(c) Concentration at $t={t_end:g}$")

    # Odds ratio between the poles of the pore, at r = R + 2 w
    rp = R + 2.0 * w
    probe = pv.PolyData(np.array([[0.0, rp, 0.0], [rp, 0.0, 0.0]])).sample(mesh)
    cy, cx = probe["c"]
    sy, sx = probe["sh"]
    ratio = (cy / (1 - cy)) / (cx / (1 - cx))
    print(f"odds ratio at r = {rp:g}: SLOTH {ratio:.4f}, exp(chi dsigma_h) with the SLOTH stress "
          f"{np.exp(chi * (sy - sx)):.4f}, with the Kirsch stress "
          f"{np.exp(chi * (kirsch_sh(rp, 0.5 * np.pi) - kirsch_sh(rp, 0.0))):.4f}")

    # Approach to equilibrium
    times = res.times("mu")
    spread = [np.ptp(res.mesh("mu", t)["mu"]) for t in times[1:]]
    a = ax[1, 1]
    a.semilogy(times[1:], spread, "o-")
    a.set_xlabel("$t$")
    a.set_ylabel("$\\max\\mu-\\min\\mu$")
    a.set_title(f"(d) Approach to equilibrium; odds ratio at $r={rp:g}$: {ratio:.3f}")

    fig.tight_layout()
    out = os.path.join(build_dir, "results.png")
    fig.savefig(out, dpi=120)
    print(f"figure: {out}")


if __name__ == "__main__":
    main()
