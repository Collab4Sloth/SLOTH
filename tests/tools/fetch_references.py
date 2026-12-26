#!/usr/bin/env python3
"""
Download the reference solutions listed in a JSON manifest (e.g. the PFHub benchmark results of
ref/pfhub_references.json). These files are not stored in the SLOTH repository: they are
downloaded from their original location, then used by compare_runs.py (--refs).

Usage:
  fetch_references.py -m ref/pfhub_references.json [-o ref/pfhub] [--force]

Manifest: {"references": [{"name": ..., "url": ..., "time": ..., "energy": ...,
           ["dofs": ...,] "description": ...}, ...]}. Each file is saved as <output>/<name>.csv.
Only the Python standard library is used.
"""
import argparse
import json
import sys
import urllib.request
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-m", "--manifest", required=True, help="JSON manifest")
    parser.add_argument("-o", "--output", default=None,
                        help="Output directory (default: <manifest dir>/pfhub)")
    parser.add_argument("--force", action="store_true", help="Download even if the file exists")
    args = parser.parse_args()

    manifest = Path(args.manifest)
    data = json.loads(manifest.read_text())
    output = Path(args.output) if args.output else manifest.parent / "pfhub"
    output.mkdir(parents=True, exist_ok=True)
    if "source" in data:
        print(f"Source: {data['source']}")

    failures = 0
    for ref in data["references"]:
        target = output / f"{ref['name']}.csv"
        if target.exists() and not args.force:
            print(f"  {ref['name']:<16} already present ({target})")
            continue
        try:
            with urllib.request.urlopen(ref["url"], timeout=60) as response:
                target.write_bytes(response.read())
            print(f"  {ref['name']:<16} downloaded -> {target}")
        except Exception as error:  # noqa: BLE001 (network errors of any kind)
            failures += 1
            print(f"  {ref['name']:<16} FAILED ({error}): {ref['url']}", file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
