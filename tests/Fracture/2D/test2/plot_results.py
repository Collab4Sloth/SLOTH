"""
Homogeneous damage of a bar under uniaxial tension (AT2, hybrid model): results against the
analytical solution (Pham et al., 2011).

Usage: python3 plot_results.py [build directory of the test]

The values (E, nu, Gc / (2 lc), rate, k) are read from coefficients.json.
All the fields are uniform. Uniaxial stress, plane strain, strain eps along x:
  eps_yy = -nu / (1 - nu) eps,  psi^+ = lambda / 2 <tr eps>_+^2 + mu sum <eps_i>_+^2,
  H = psi^+ (monotonic loading),  d = 2 H / (Gc / lc + 2 H),
  sigma = ((1 - d)^2 + k) E' eps,  E' = E / (1 - nu^2).
In the staggered scheme, the damage of step n uses the history of step n - 1.
Figure results.png, written in the build directory:
  (a) damage against strain, (b) stress against strain with the peak stress,
  (c) errors of d, H and eps_yy against the analytical values.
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
LX, LY = 1.0, 0.1  # bar (main.cpp)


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

    def probe(self, field, time, points):
        reader = self.readers[field]
        reader.set_active_time_value(time)
        return pv.PolyData(np.asarray(points, dtype=float)).sample(reader.read().combine())[field]


def main():
    build_dir = sys.argv[1] if len(sys.argv) > 1 else "."
    lam, mu = lame(constants("Lambda0")["E0"], constants("Lambda0")["nu"])
    k = constants("DegradedLambda")["k"]
    gl = 2.0 * constants("CrackEnergyAT2")["gcl"]  # Gc / lc
    rate = constants("ImposedDisplacement")["rate"]
    nu = lam / (2.0 * (lam + mu))
    e_prime = 4.0 * mu * (lam + mu) / (lam + 2.0 * mu)  # E / (1 - nu^2)

    def psi_plus(eps):
        eyy = -nu / (1.0 - nu) * eps
        tr = eps + eyy
        pos = lambda v: np.maximum(v, 0.0)
        return 0.5 * lam * pos(tr) ** 2 + mu * (pos(eps) ** 2 + pos(eyy) ** 2)

    def damage(h):
        return 2.0 * h / (gl + 2.0 * h)

    def stress(eps, d):
        return ((1.0 - d) ** 2 + k) * e_prime * eps

    # Peak stress of the continuous response: psi^+ = a eps^2, sigma = E' eps / (1 + b eps^2)^2,
    # b = 2 a / (Gc / lc): eps_c = 1 / sqrt(3 b), sigma_c = 9 / 16 E' eps_c
    a = psi_plus(1.0)
    eps_c = 1.0 / np.sqrt(3.0 * 2.0 * a / gl)
    sig_c = 9.0 / 16.0 * e_prime * eps_c
    print(f"peak (hybrid, plane strain): eps_c = {eps_c:.5f}, sigma_c = {sig_c:.5f}")
    print(f"1D AT2 (Pham et al.) with E': sigma_c = 3 sqrt(3) / 16 sqrt(E' Gc / lc) = "
          f"{3.0 * np.sqrt(3.0) / 16.0 * np.sqrt(e_prime * gl):.5f}")

    res = Results(os.path.join(build_dir, "Saves"))
    times = res.times("d")
    centre = [[0.5 * LX, 0.5 * LY, 0.0]]
    num = {f: np.array([res.probe(f, t, centre)[0] for t in times]) for f in ("d", "H")}
    eps = np.array([res.probe("ux", t, [[LX, 0.5 * LY, 0.0]])[0] for t in times]) / LX
    eyy = np.array([res.probe("uy", t, [[0.5 * LX, LY, 0.0]])[0] for t in times]) / LY

    # Analytical values of the staggered scheme
    eps_a = rate * times / LX
    h_a = psi_plus(eps_a)
    d_a = np.concatenate([[0.0], damage(h_a[:-1])])
    sig_num = ((1.0 - num["d"]) ** 2 + k) * (lam * (eps + eyy) + 2.0 * mu * eps)
    sig_a = stress(eps_a, d_a)
    err = {"$d$": np.abs(num["d"] - d_a), "$\\mathcal{H}$": np.abs(num["H"] - h_a),
           "$\\varepsilon_{yy}$": np.abs(eyy + nu / (1.0 - nu) * eps_a),
           "$\\varepsilon_{xx}$": np.abs(eps - eps_a)}
    for name, e in err.items():
        plain = name.replace("$", "").replace("\\mathcal{H}", "H").replace("\\varepsilon", "eps")
        print(f"max error {plain}: {e.max():.3e}")
    i_peak = np.argmax(sig_num)
    print(f"computed peak: eps = {eps[i_peak]:.5f}, sigma = {sig_num[i_peak]:.5f}")

    eps_c_curve = np.linspace(0.0, eps_a[-1], 400)
    d_curve = damage(psi_plus(eps_c_curve))

    fig, ax = plt.subplots(1, 3, figsize=(16, 5))
    a0 = ax[0]
    a0.plot(eps, num["d"], "o", ms=4, label="SLOTH")
    a0.plot(eps_a, d_a, "k+", label="analytical, staggered: $d_n=d(\\mathcal{H}_{n-1})$")
    a0.plot(eps_c_curve, d_curve, "k-", lw=0.8,
            label="analytical: $d=2\\psi^+/(G_c/l_c+2\\psi^+)$")
    a0.set_xlabel("$\\varepsilon$")
    a0.set_ylabel("$d$")
    a0.set_title("(a) Damage")
    a0.legend(fontsize=8)

    a1 = ax[1]
    a1.plot(eps, sig_num, "o", ms=4, label="SLOTH")
    a1.plot(eps_a, sig_a, "k+", label="analytical, staggered")
    a1.plot(eps_c_curve, stress(eps_c_curve, d_curve), "k-", lw=0.8, label="analytical")
    a1.plot([eps_c], [sig_c], "r*", ms=12,
            label=f"peak $\\sigma_c=\\frac{{9}}{{16}}E'\\varepsilon_c={sig_c:.4f}$")
    a1.set_xlabel("$\\varepsilon$")
    a1.set_ylabel("$\\sigma$")
    a1.set_title("(b) Stress")
    a1.legend(fontsize=8)

    a2 = ax[2]
    for name, e in err.items():
        a2.semilogy(eps_a, np.maximum(e, 1e-17), ".", label=name)
    a2.set_xlabel("$\\varepsilon$")
    a2.set_ylabel("|SLOTH - analytical|")
    a2.set_title("(c) Errors")
    a2.legend(fontsize=8)

    fig.tight_layout()
    out = os.path.join(build_dir, "results.png")
    fig.savefig(out, dpi=120)
    print(f"figure: {out}")


if __name__ == "__main__":
    main()
