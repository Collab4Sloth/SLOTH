"""
Bi-material bar with a diffuse interface: results against the analytical solution.

Usage: python3 plot_results.py [build directory of the test]

The values (A, kappa, x0, E_1, E_2, nu, sigma) are read from coefficients.json.
  Phase field (Cahn-Hilliard equilibrium of a plane interface, Cahn and Hilliard, 1958):
    c(x) = (1 + tanh((x - x0) / w)) / 2,  w = sqrt(2 kappa / A),
  uniaxial strain (uy = 0), constant stress sigma along x:
    ux(x) = sigma int_0^x ds / (lambda + 2 mu)(c(s)),  for any profile c(x).
Figure results.png, written in the build directory:
  (a) phase field at the final time, (b) displacement ux at the final time,
  (c) approach to equilibrium: max |c - c_exact| against time.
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
LX, LY, NX = 2.0, 0.08, 100  # bar and number of elements along x (main.cpp)


def constants(class_name):
    """Constants '(name:value)' of a coefficient of coefficients.json"""
    with open(os.path.join(SOURCE_DIR, "coefficients.json")) as f:
        coefs = {c["class_name"]: c for c in json.load(f)}
    pairs = re.findall(r"\((\w+):([^)]+)\)", coefs[class_name]["constants"])
    return {k: float(v) for k, v in pairs if v != "T"}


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

    def probe(self, field, time, points):
        reader = self.readers[field]
        reader.set_active_time_value(time)
        return pv.PolyData(points).sample(reader.read().combine())[field]


def cumulative_integral(x, f):
    return np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(x))])


def main():
    build_dir = sys.argv[1] if len(sys.argv) > 1 else "."
    e = constants("DoubleWellEnergy")
    w = np.sqrt(2.0 * e["kappa"] / e["A"])
    x0 = constants("InitialPhase")["x0"]
    young = constants("PhaseLambda")
    nu = young["nu"]
    sigma = constants("Traction")["sigma"]

    def p_modulus(c):
        h = c**3 * (6.0 * c**2 - 15.0 * c + 10.0)
        e_c = young["E_2"] + (young["E_1"] - young["E_2"]) * h
        return e_c * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu))  # lambda + 2 mu

    def c_exact(x):
        return 0.5 * (1.0 + np.tanh((x - x0) / w))

    res = Results(os.path.join(build_dir, "Saves"))
    times = res.times("c")
    x = np.linspace(0.0, LX, NX + 1)
    line = np.column_stack([x, np.full_like(x, 0.5 * LY), np.zeros_like(x)])
    t_end = times[-1]
    c = res.probe("c", t_end, line)
    ux = res.probe("ux", t_end, line)
    uy = res.probe("uy", t_end, line)

    xf = np.linspace(0.0, LX, 20001)
    ux_exact = sigma * cumulative_integral(xf, 1.0 / p_modulus(c_exact(xf)))
    ux_exact_nodes = np.interp(x, xf, ux_exact)
    # Same relation with the computed phase field (piecewise linear between the nodes)
    ux_from_c = sigma * cumulative_integral(xf, 1.0 / p_modulus(np.interp(xf, x, c)))
    print(f"interface width w = {w:g}, t = {t_end:g}")
    print(f"max |c - c_exact| = {np.abs(c - c_exact(x)).max():.3e}")
    print(f"max |ux - ux_exact| / ux_exact(L) = "
          f"{np.abs(ux - ux_exact_nodes).max() / ux_exact[-1]:.3e}; with the computed c: "
          f"{np.abs(ux - np.interp(x, xf, ux_from_c)).max() / ux_exact[-1]:.3e}; "
          f"max |uy| = {np.abs(uy).max():.3e}")

    fig, ax = plt.subplots(1, 3, figsize=(16, 5))
    ax[0].plot(x, c, "o", ms=3, label=f"SLOTH, $t={t_end:g}$")
    ax[0].plot(x, res.probe("c", times[0], line), "-", color="0.6", lw=0.8, label="initial")
    ax[0].plot(xf, c_exact(xf), "k-", lw=0.8,
               label=f"$(1+\\tanh((x-x_0)/w))/2$, $w=\\sqrt{{2\\kappa/A}}={w:g}$")
    ax[0].set_xlabel("$x$")
    ax[0].set_ylabel("$c$")
    ax[0].set_title("(a) Phase field: Cahn-Hilliard equilibrium")
    ax[0].legend(fontsize=8)

    ax[1].plot(x, ux, "o", ms=3, label=f"SLOTH, $t={t_end:g}$")
    ax[1].plot(xf, ux_exact, "k-", lw=0.8,
               label="$\\sigma\\int_0^x ds/(\\lambda+2\\mu)(c_{exact}(s))$")
    ax[1].set_xlabel("$x$")
    ax[1].set_ylabel("$u_x$")
    ax[1].set_title("(b) Displacement (uniaxial strain)")
    ax[1].legend(fontsize=8)

    err = [np.abs(res.probe("c", t, line) - c_exact(x)).max() for t in times]
    ax[2].semilogy(times, np.maximum(err, 1e-17), "o-", ms=3)
    ax[2].set_xlabel("$t$")
    ax[2].set_ylabel("$\\max|c-c_{exact}|$")
    ax[2].set_title("(c) Approach to equilibrium")

    fig.tight_layout()
    out = os.path.join(build_dir, "results.png")
    fig.savefig(out, dpi=120)
    print(f"figure: {out}")


if __name__ == "__main__":
    main()
