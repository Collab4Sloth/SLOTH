#!/usr/bin/env python3
"""
Conservation check of a species: relative drift of its inventory in a time_specialized.csv file.

The inventory is the first column whose name starts with --column (e.g. rho_integral for the
column rho_integral[-]). Its drift is max |I(t) - I(t_1)| / |I(t_1)| over the saved rows, t_1
being the first saved time (end of the first step). The check fails if the drift exceeds
--tolerance.

Usage: python3 check_inventory.py --column rho_integral --tolerance 1e-11 file.csv [file.csv ...]
"""
import argparse
import csv
import sys


def drift(path, column):
    """Relative drift of the inventory of the file and the name of its column."""
    with open(path, newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        sys.exit(f"{path}: empty file")
    key = next((k for k in rows[0].keys() if k.startswith(column)), None)
    if key is None:
        sys.exit(f"{path}: no column {column}")
    inventory = [float(r[key]) for r in rows]
    reference = inventory[0]
    if reference == 0.:
        sys.exit(f"{path}: zero inventory in the first row")
    return max(abs(value - reference) for value in inventory) / abs(reference), key, len(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument("--column", required=True, help="beginning of the name of the column")
    parser.add_argument("--tolerance", type=float, required=True,
                        help="largest relative drift allowed")
    parser.add_argument("files", nargs="+", help="time_specialized.csv files")
    args = parser.parse_args()

    failed = False
    for path in args.files:
        value, key, rows = drift(path, args.column)
        status = "ok" if value <= args.tolerance else "FAILED"
        print(f"{path}: {key}, {rows} rows, relative drift {value:.2e} "
              f"(tolerance {args.tolerance:.0e}) {status}")
        failed = failed or value > args.tolerance
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
