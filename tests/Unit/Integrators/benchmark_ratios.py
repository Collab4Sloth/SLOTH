#!/usr/bin/env python3
"""
Ratios generic / reference of the assembly times measured by the hidden tests [benchmark] of
test_PointIntegrator.cpp.

Usage (Release build, one MPI rank):
    ./Unit_PointIntegrator "[benchmark]" --benchmark-samples 10 -r xml -o times.xml
    python3 benchmark_ratios.py times.xml [--times]

Reads the Catch2 XML report (BenchmarkResults elements, values in nanoseconds), whose benchmark
names are "<case> | Q<order> | <n>x<n> | <generic|reference> | <residual|Jacobian>", and prints a
Markdown table: for each case, order and mesh, the ratios generic / reference of the residual,
of the Jacobian and of one Newton iteration (residual + Jacobian); below 1 the generic integrator
is faster. With --times, the mean times in ms are printed as well.

Copyright CEA (C) 2026
@author Clément Introïni (clement.introini@cea.fr)

This file is part of SLOTH, distributed under the GNU Lesser General Public License v3 or later.
"""

import argparse
import sys
import xml.etree.ElementTree as ET
from collections import OrderedDict

LABELS = ("generic", "reference")
OPERATIONS = ("residual", "Jacobian")


def read_times(path):
    """Mean and standard deviation (ms) of each benchmark, keyed by its name fields."""
    times = OrderedDict()
    root = ET.parse(path).getroot()
    for result in root.iter("BenchmarkResults"):
        fields = [f.strip() for f in result.get("name", "").split("|")]
        if len(fields) != 5:
            continue  # not a measure of test_PointIntegrator.cpp
        case, order, mesh, label, operation = fields
        mean = result.find("mean")
        std = result.find("standardDeviation")
        if mean is None:
            continue
        key = (case, order, mesh)
        times.setdefault(key, {})[(label, operation)] = (
            float(mean.get("value")) * 1.e-6,
            float(std.get("value")) * 1.e-6 if std is not None else float("nan"),
        )
    return times


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("report", help="Catch2 XML report (-r xml -o <file>)")
    parser.add_argument("--times", action="store_true", help="print the mean times in ms")
    args = parser.parse_args()

    times = read_times(args.report)
    if not times:
        sys.exit("No benchmark result found in " + args.report +
                 " (expected: Catch2 XML report of the tests [benchmark]).")

    header = ["Case", "Order", "Mesh"]
    if args.times:
        header += ["Residual ref (ms)", "Residual gen (ms)"]
    header += ["Residual"]
    if args.times:
        header += ["Jacobian ref (ms)", "Jacobian gen (ms)"]
    header += ["Jacobian", "Newton"]
    print("| " + " | ".join(header) + " |")
    print("|" + "---|" * len(header))

    for (case, order, mesh), t in times.items():
        missing = [(l, o) for l in LABELS for o in OPERATIONS if (l, o) not in t]
        if missing:
            print(f"| {case} | {order} | {mesh} | incomplete: {missing} |")
            continue
        ref_r, gen_r = t[("reference", "residual")][0], t[("generic", "residual")][0]
        ref_j, gen_j = t[("reference", "Jacobian")][0], t[("generic", "Jacobian")][0]
        row = [case, order, mesh]
        if args.times:
            row += [f"{ref_r:.2f}", f"{gen_r:.2f}"]
        row += [f"{gen_r / ref_r:.2f}"]
        if args.times:
            row += [f"{ref_j:.2f}", f"{gen_j:.2f}"]
        row += [f"{gen_j / ref_j:.2f}", f"{(gen_r + gen_j) / (ref_r + ref_j):.2f}"]
        print("| " + " | ".join(row) + " |")


if __name__ == "__main__":
    main()
