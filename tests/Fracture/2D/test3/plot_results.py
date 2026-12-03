"""
Regularized profile of a crack (AT2): results against the analytical solution (Miehe et al.,
2010; Bourdin et al., 2008).

Usage: python3 plot_results.py [build directory of the test]

The values (Gc / (2 lc), lc) are read from coefficients.json.
Half of a crack on the side x = 0 (d = 1), no flux at x = L. Minimum of the crack energy:
  d(x) = cosh((L - x) / lc) / cosh(L / lc)   (exp(-x / lc) for L >> lc),
  Gamma = int_0^L Gc / (2 lc) (d^2 + lc^2 d'^2) dx = Gc / 2 tanh(L / lc)   (half of Gc).
The energy of the finite element solution is computed exactly from the nodal values (linear
elements along x); it is above the minimum of the continuous problem.
Figure results.png, written in the build directory: (a) profile, (b) pointwise error.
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
LX, LY, NX = 1.0, 0.02, 100  # strip and number of elements along x (main.cpp)


def constants(class_name):
    """Constants '(name:value)' of a coefficient of coefficients.json"""
    with open(os.path.join(SOURCE_DIR, "coefficients.json")) as f:
        coefs = {c["class_name"]: c for c in json.load(f)}
    pairs = re.findall(r"\((\w+):([^)]+)\)", coefs[class_name]["constants"])
    return {k: float(v) for k, v in pairs if v != "T"}


def main():
    build_dir = sys.argv[1] if len(sys.argv) > 1 else "."
    c = constants("CrackEnergyAT2")
    gcl, lc = c["gcl"], c["lc"]
    gc = 2.0 * lc * gcl

    pvd = glob.glob(os.path.join(build_dir, "Saves", "Damage", "*.pvd"))[0]
    reader = pv.get_reader(pvd)
    reader.set_active_time_value(reader.time_values[-1])
    mesh = reader.read().combine()

    # Nodal values along the middle line
    x = np.linspace(0.0, LX, NX + 1)
    pts = np.column_stack([x, np.full_like(x, 0.5 * LY), np.zeros_like(x)])
    d = pv.PolyData(pts).sample(mesh)["d"]
    d_exact = np.cosh((LX - x) / lc) / np.cosh(LX / lc)

    # Energy of the piecewise linear profile, exact integration
    h = np.diff(x)
    d1, d2 = d[:-1], d[1:]
    gamma_h = gcl * np.sum(h * (d1**2 + d1 * d2 + d2**2) / 3.0 + lc**2 * (d2 - d1) ** 2 / h)
    gamma = 0.5 * gc * np.tanh(LX / lc)
    print(f"max |d - d_exact| = {np.abs(d - d_exact).max():.3e}")
    print(f"Gamma (half crack): SLOTH {gamma_h:.6f}, exact Gc/2 tanh(L/lc) = {gamma:.6f}, "
          f"relative difference {gamma_h / gamma - 1.0:.3e}")

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
    xf = np.linspace(0.0, LX, 500)
    ax[0].plot(x, d, "o", ms=3, label="SLOTH")
    ax[0].plot(xf, np.cosh((LX - xf) / lc) / np.cosh(LX / lc), "k-", lw=0.8,
               label="$\\cosh((L-x)/l_c)/\\cosh(L/l_c)$")
    ax[0].set_xlabel("$x$")
    ax[0].set_ylabel("$d$")
    ax[0].set_title(f"(a) Profile; $\\Gamma_h/\\Gamma-1={gamma_h / gamma - 1.0:.2e}$ "
                    f"($\\Gamma=G_c/2$)")
    ax[0].legend()
    ax[1].semilogy(x, np.maximum(np.abs(d - d_exact), 1e-17), ".")
    ax[1].set_xlabel("$x$")
    ax[1].set_ylabel("$|d-d_{exact}|$")
    ax[1].set_title(f"(b) Pointwise error, $h=l_c/{lc / (LX / NX):g}$")

    fig.tight_layout()
    out = os.path.join(build_dir, "results.png")
    fig.savefig(out, dpi=120)
    print(f"figure: {out}")


if __name__ == "__main__":
    main()
