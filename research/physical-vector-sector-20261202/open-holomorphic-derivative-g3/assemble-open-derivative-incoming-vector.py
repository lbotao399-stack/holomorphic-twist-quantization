#!/usr/bin/env python3
"""Join the two-method plain-derivative sequence checkpoints."""
import argparse
import json
from pathlib import Path

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("out",type=Path)
    args = parser.parse_args()
    seqs = ("", "3g", "4g", "3g|3g", "3g|4g", "4g|3g", "3g|3g|3g")
    tables = {}
    for method in ("taylor","simplex"):
        rows = {}
        for index, seq in enumerate(seqs):
            prefix = "" if index < 3 else "bose-"
            p = args.out/"check"/f"{prefix}{method}-partial-{seq.replace('|','_')}.json"
            data = json.loads(p.read_text())
            rows.update({f"partial {seq} :: {name}":table for name,table in data.items()})
        tables[method] = rows
    assert tables["taylor"] == tables["simplex"], "independent radial integrations disagree"
    for method, rows in tables.items():
        dest = args.out/f"{method}-partial.json"
        dest.with_suffix(".tmp").write_text(json.dumps(rows,indent=0)+"\n")
        dest.with_suffix(".tmp").replace(dest)

if __name__ == "__main__":
    main()
