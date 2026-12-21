#!/usr/bin/env python3
"""
Compare SLOTH runs between them and with reference solutions (e.g. PFHub benchmarks).

For each SLOTH run (time_specialized CSV file, optionally the MATimers.<np>.perf file of the
profiling), prints: number of time-steps, final time, final energy, final/maximum/mean number of
degrees of freedom (column DOFs[-], parameter "enable_compute_dofs" of the post-processing) and
wall-clock time of the run (root timer of the .perf file). For the references, prints the final
time and energy, and the number of degrees of freedom if available.
Optionally, plots the energy and the number of DOFs versus time (matplotlib).

Usage:
  compare_runs.py --run LABEL=CSV[,PERF] [--run ...] [--ref LABEL=CSV,TIME_COL,ENERGY_COL[,DOFS_COL]]
                  [--refs MANIFEST.json] [--energy-col COL] [--plot FILE.png] [--logx]

--refs adds all the references of a manifest (ref/pfhub_references.json), read in
<manifest dir>/pfhub/<name>.csv once downloaded with fetch_references.py (not stored in the
repository).

Examples (from the build directory of the test, after the long runs and
  python3 fetch_references.py -m ref/pfhub_references.json):
  # Spinodal decomposition (CahnHilliard/2D/test2)
  python3 compare_runs.py \
      --run implicit=Saves_imp/CahnHilliard/time_specialized.csv,imp/MATimers.1.perf \
      --run bdf2=Saves_BDF2/CahnHilliard/time_specialized.csv \
      --refs ref/pfhub_references.json --plot spinodal.png --logx
  # Ostwald ripening (Studies/ostwald/test2)
  python3 compare_runs.py --run uniform=Saves/CahnHilliard/time_specialized.csv,MATimers.2.perf \
      --run amr=../test2_amr/Saves/CahnHilliard/time_specialized.csv,../test2_amr/MATimers.2.perf \
      --refs ref/pfhub_references.json --plot ostwald.png --logx

Only the Python standard library is required (matplotlib for --plot).
"""
import argparse
import csv
import json
import math
import sys
from pathlib import Path


def read_csv(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        sys.exit(f"Empty file: {path}")
    return rows


def column(rows, name, path):
    if name not in rows[0]:
        sys.exit(f"Column '{name}' not found in {path}: {list(rows[0].keys())}")
    return [float(r[name]) for r in rows]


def wall_time(perf):
    """Duration of the root timer of a MATimers .perf file (first line: root n time percent)."""
    with open(perf) as f:
        for line in f:
            parts = line.split()
            if parts and parts[0] == "root":
                return float(parts[2])
    return math.nan


def parse_run(spec):
    label, _, paths = spec.partition("=")
    parts = paths.split(",")
    return label, parts[0], (parts[1] if len(parts) > 1 else None)


def parse_ref(spec):
    label, _, paths = spec.partition("=")
    parts = paths.split(",")
    if len(parts) < 3:
        sys.exit(f"--ref {spec}: expected LABEL=CSV,TIME_COL,ENERGY_COL[,DOFS_COL]")
    return label, parts[0], parts[1], parts[2], (parts[3] if len(parts) > 3 else None)


def fmt(x, spec=".6g"):
    return "-" if x is None or (isinstance(x, float) and math.isnan(x)) else format(x, spec)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run", action="append", default=[], help="LABEL=CSV[,PERF]")
    parser.add_argument("--ref", action="append", default=[],
                        help="LABEL=CSV,TIME_COL,ENERGY_COL[,DOFS_COL]")
    parser.add_argument("--refs", action="append", default=[],
                        help="JSON manifest of references (see fetch_references.py)")
    parser.add_argument("--energy-col", default="Density[J.m-3]",
                        help="Energy column of the SLOTH files (default: Density[J.m-3])")
    parser.add_argument("--plot", help="Writes the energy and DOFs versus time in this file")
    parser.add_argument("--no-dofs", action="store_true",
                        help="Plots only the energy (no DOFs panel)")
    parser.add_argument("--logx", action="store_true", help="Logarithmic time axis")
    args = parser.parse_args()
    for manifest in args.refs:
        folder = Path(manifest).parent / "pfhub"
        for ref in json.loads(Path(manifest).read_text())["references"]:
            path = folder / (ref["name"] + ".csv")
            if not path.exists():
                print(f"Warning: {path} not found (run fetch_references.py -m {manifest})",
                      file=sys.stderr)
                continue
            spec = f"{ref['name']}={path},{ref['time']},{ref['energy']}"
            if ref.get("dofs"):
                spec += f",{ref['dofs']}"
            args.ref.append(spec)
    if not args.run and not args.ref:
        parser.error("nothing to compare")

    curves = []  # (label, time, energy, dofs or None, is_ref)
    header = f"{'case':<14}{'steps':>8}{'t_final':>12}{'energy':>14}{'DOFs end':>11}" \
             f"{'DOFs max':>11}{'DOFs mean':>11}{'wall [s]':>11}"
    print(header)
    print("-" * len(header))
    for spec in args.run:
        label, path, perf = parse_run(spec)
        rows = read_csv(path)
        t = column(rows, "Time[s]", path)
        e = column(rows, args.energy_col, path)
        dofs = column(rows, "DOFs[-]", path) if "DOFs[-]" in rows[0] else None
        wt = wall_time(perf) if perf else math.nan
        print(f"{label:<14}{len(t):>8}{fmt(t[-1]):>12}{fmt(e[-1]):>14}"
              f"{fmt(dofs[-1] if dofs else None, '.0f'):>11}"
              f"{fmt(max(dofs) if dofs else None, '.0f'):>11}"
              f"{fmt(sum(dofs) / len(dofs) if dofs else None, '.0f'):>11}{fmt(wt, '.4g'):>11}")
        curves.append((label, t, e, dofs, False))
    for spec in args.ref:
        label, path, tcol, ecol, dcol = parse_ref(spec)
        rows = read_csv(path)
        t = column(rows, tcol, path)
        e = column(rows, ecol, path)
        dofs = column(rows, dcol, path) if dcol and dcol in rows[0] else None
        # Drop the empty first rows of some references (energy 0 at t = 0)
        keep = [i for i in range(len(t)) if e[i] != 0.0]
        t, e = [t[i] for i in keep], [e[i] for i in keep]
        dofs = [dofs[i] for i in keep] if dofs else None
        print(f"{label + ' (ref)':<14}{len(t):>8}{fmt(t[-1]):>12}{fmt(e[-1]):>14}"
              f"{fmt(dofs[-1] if dofs else None, '.0f'):>11}"
              f"{fmt(max(dofs) if dofs else None, '.0f'):>11}"
              f"{fmt(sum(dofs) / len(dofs) if dofs else None, '.0f'):>11}{'-':>11}")
        curves.append((label, t, e, dofs, True))

    if args.plot:
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
        except ImportError:
            sys.exit("matplotlib is required for --plot")
        with_dofs = not args.no_dofs and any(c[3] for c in curves)
        fig, axes = plt.subplots(1, 2 if with_dofs else 1, figsize=(12 if with_dofs else 6, 4.5))
        axes = axes if with_dofs else [axes]
        for label, t, e, dofs, is_ref in curves:
            style = "--" if is_ref else "-"
            axes[0].plot(t, e, style, label=label)
            if with_dofs and dofs:
                axes[1].plot(t, dofs, style, label=label)
        axes[0].set_xlabel("time")
        axes[0].set_ylabel("total free energy")
        if with_dofs:
            axes[1].set_xlabel("time")
            axes[1].set_ylabel("degrees of freedom")
        for ax in axes:
            if args.logx:
                ax.set_xscale("log")
            ax.grid(True, alpha=0.3)
            ax.legend()
        fig.tight_layout()
        fig.savefig(args.plot, dpi=150)
        print(f"Figure written in {args.plot}")


if __name__ == "__main__":
    main()
