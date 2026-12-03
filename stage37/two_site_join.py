"""Assemble the two-active-site and the two spectator placements in panel order."""
import argparse
import gzip
import json
from pathlib import Path

from two_site_amplitudes import HERE, catalog, tl


def assemble(zero, first, second, spectators, dest):
    dest.mkdir(parents=True, exist_ok=True)
    manifest = []
    for side in (None, "left", "right"):
        for old, (arity, graph, embedding) in enumerate(catalog(side)):
            index = len(manifest)
            record = dict(arity=arity, **tl.manifest(graph, embedding))
            manifest.append(record)
            for seg in (1, 2):
                for kind in ("site", "plane"):
                    source = (zero if kind == "site" else (first, second)[seg - 1]) if side is None else spectators
                    prefix = kind if side is None else f"{kind}_{side}"
                    filename = source / f"{prefix}_{seg}_{old:03}.json.gz"
                    with gzip.open(filename, "rt") as fp:
                        row = json.load(fp)
                    assert row["graph"] == json.loads(json.dumps(record)) and row["index"] == old
                    row["index"] = index
                    with gzip.GzipFile(str(dest/f"{kind}_{seg}_{index:03}.json.gz"), "wb", mtime=0) as out:
                        out.write(json.dumps(row, separators=(",",":")).encode())
    (HERE/"two_site_incidence.json").write_text(json.dumps(manifest, separators=(",",":"))+"\n")
    print(len(manifest), "ordered ribbon graphs on each segment")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for label in ("zero", "first", "second", "spectators", "destination"):
        parser.add_argument(label, type=Path)
    args = parser.parse_args()
    assemble(args.zero, args.first, args.second, args.spectators, args.destination)
