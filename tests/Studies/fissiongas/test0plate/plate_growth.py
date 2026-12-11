#!/usr/bin/env python3
"""Growth constant of the beta plate (Aagesen et al., Phys. Rev. E 98, 023309 (2018), Sec. III.C).

The half-thickness T is the column eta_b_integral of the time_specialized.csv files written by
FissionGas1Dtest0plate (Saves/PlateMono/time_specialized.csv for the monolithic scheme,
Saves/Plate/OrderParameters_time_specialized.csv for the staged one).

The planar problem is invariant by translation: the interface advances from x0 as in Zener's
solution, T = x0 + alpha1 sqrt(D t) once the diffuse interface has relaxed. The script fits, as in
the paper (slope 0.073 +- 8e-5 for dx = 1), T = alpha1 sqrt(D) sqrt(t) + b on t >= t_start
(b close to x0).
The reference alpha1 = 2 lambda solves sqrt(pi) lambda exp(lambda^2) erfc(lambda) = Omega,
Omega = (c_m - c_alpha) / (c_beta - c_alpha) (planar growth, precipitate at fixed composition);
Zener's approximation used in the paper is K1 (c_m - c_alpha) / sqrt((c_beta - c_m)(c_beta -
c_alpha)), K1 = 1.13.

With several files (e.g. runs at constant time steps -noadapt -dt ...), one line per file: the
error on alpha1 then measures the convergence in dt.

Usage: python3 plate_growth.py [--start T_START] [--check TOL] [--check-inventory TOL]
                             file1.csv [file2.csv ...]
"""
import argparse
import csv
import math
import sys


def reference_alpha(c_alpha=0.1, c_beta=0.9, c_matrix=0.15):
    """Exact growth constant 2 lambda (bisection) and Zener's approximation."""
    omega = (c_matrix - c_alpha) / (c_beta - c_alpha)

    def f(lam):
        return math.sqrt(math.pi) * lam * math.exp(lam * lam) * math.erfc(lam) - omega

    low, high = 1.e-12, 5.
    for _ in range(200):
        mid = 0.5 * (low + high)
        if f(low) * f(mid) <= 0.:
            high = mid
        else:
            low = mid
    zener = 1.13 * (c_matrix - c_alpha) / math.sqrt((c_beta - c_matrix) * (c_beta - c_alpha))
    return 2. * 0.5 * (low + high), zener


def read(path):
    """Time, half-thickness and, if present, the inventory of the species."""
    with open(path, newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        sys.exit(f"{path}: empty file")
    keys = rows[0].keys()
    time_key = next(k for k in keys if k.startswith("Time"))
    thickness_key = next((k for k in keys if k.startswith("eta_b_integral")), None)
    if thickness_key is None:
        sys.exit(f"{path}: no column eta_b_integral")
    inventory_key = next((k for k in keys if k.startswith("rho_integral")), None)
    t = [float(r[time_key]) for r in rows]
    T = [float(r[thickness_key]) for r in rows]
    inventory = [float(r[inventory_key]) for r in rows] if inventory_key else None
    return t, T, inventory


def linear_fit(x, y):
    """Least squares y = a x + b: (a, b, standard error of a)."""
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxx = sum((xi - mx) ** 2 for xi in x)
    sxy = sum((xi - mx) * (yi - my) for xi, yi in zip(x, y))
    a = sxy / sxx
    b = my - a * mx
    residual = sum((yi - a * xi - b) ** 2 for xi, yi in zip(x, y))
    error = math.sqrt(residual / max(n - 2, 1) / sxx)
    return a, b, error


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("files", nargs="+")
    parser.add_argument("--start", type=float, default=None,
                        help="start of the fit (default: half of the final time)")
    parser.add_argument("--diffusivity", type=float, default=1.)
    parser.add_argument("--check", type=float, default=None,
                        help="fail if the relative error on alpha1 exceeds CHECK")
    parser.add_argument("--check-inventory", type=float, default=None,
                        help="fail if the relative drift of the inventory (column rho_integral) "
                             "exceeds CHECK_INVENTORY")
    args = parser.parse_args()

    exact, zener = reference_alpha()
    print(f"reference alpha1 sqrt(D): exact {exact * math.sqrt(args.diffusivity):.5f}, "
          f"Zener (paper) {zener * math.sqrt(args.diffusivity):.5f}")
    print(f"{'file':<50} {'points':>6} {'T(end)':>9} {'a1 sqrt(D)':>18} {'error':>9} "
          f"{'intercept':>9} {'inventory drift':>15}")
    failed = False
    failed_inventory = False
    for path in args.files:
        t, T, inventory = read(path)
        start = args.start if args.start is not None else 0.5 * t[-1]
        window = [(ti, Ti) for ti, Ti in zip(t, T) if ti >= start]
        if len(window) < 3:
            sys.exit(f"{path}: fewer than 3 points after t = {start}")
        slope, intercept, slope_error = linear_fit([math.sqrt(ti) for ti, _ in window],
                                                   [Ti for _, Ti in window])
        alpha = slope / math.sqrt(args.diffusivity)
        error = alpha / exact - 1.
        drift = "-"
        if inventory:
            relative_drift = max(abs(i - inventory[0]) for i in inventory) / abs(inventory[0])
            drift = f"{relative_drift:.2e}"
            if args.check_inventory is not None and relative_drift > args.check_inventory:
                failed_inventory = True
        elif args.check_inventory is not None:
            sys.exit(f"{path}: no column rho_integral for --check-inventory")
        print(f"{path:<50} {len(window):>6} {T[-1]:>9.3f} {slope:>9.5f}+-{slope_error:.1e} "
              f"{error:>+9.2e} {intercept:>9.3f} {drift:>15}")
        if args.check is not None and abs(error) > args.check:
            failed = True
    if failed:
        sys.exit(f"relative error on alpha1 above {args.check}")
    if failed_inventory:
        sys.exit(f"relative drift of the inventory above {args.check_inventory}")


if __name__ == "__main__":
    main()
