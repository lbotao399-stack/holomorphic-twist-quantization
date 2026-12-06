#!/usr/bin/env python3
"""Direct ordinary incoming three-vector pole, with independent exterior jets."""
import argparse
from ast import literal_eval
from collections import defaultdict
from itertools import permutations
from functools import lru_cache
import importlib.util
import json
from pathlib import Path
import sympy as S

d = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("incoming", d / "replay-open-derivative-antifield-incoming.py")
A = importlib.util.module_from_spec(spec)
spec.loader.exec_module(A)
L, MD, P = A.L, A.MD, A.P

def fixed_external_order(ring_type):
    class Representative(ring_type):
        def evaluate(self, terms, legs, lines, assign, externals, results):
            if tuple(assign[k] for k in sorted(assign)) == (0, 1, 2):
                super().evaluate(terms, legs, lines, assign, externals, results)
    return Representative

@lru_cache(None)
def color_permutation(key, permutation):
    color_map = dict(zip("CDE", ("CDE"[i] for i in permutation)))
    return L.ck_json(tuple(tuple(tuple(color_map.get(x,x) for x in tensor)
                                  for tensor in part) for part in L.ck_load(key)))

def restore_external_permutations(rows):
    full = defaultdict(lambda: defaultdict(lambda: S.S.Zero))
    variables = tuple(x for j in range(3) for k in ("V","p") for x in L.LEGS[j][k])
    for perm in permutations(range(3)):
        slots = dict(zip(variables, (x for j in perm for k in ("V","p") for x in L.LEGS[j][k])))
        for label, row in rows.items():
            name, placements = label.split(" :: ", 1)
            places = tuple(sorted((f"V{perm[int(leg[1:])]}", vertex)
                                  for leg, vertex in literal_eval(placements)))
            for ck, val in row.items():
                full[f"{name} :: {places}"][color_permutation(ck, perm)] += S.sympify(val).xreplace(slots)
    return {lab:{c:str(S.expand(v)) for c,v in row.items() if S.expand(v)}
            for lab,row in sorted(full.items())}

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("method", choices=("taylor", "simplex"))
    parser.add_argument("output", type=Path)
    parser.add_argument("--part", choices=("partial", "connection"))
    parser.add_argument("--sequence")
    parser.add_argument("--checkpoint", type=Path)
    parser.add_argument("--bose-representative", action="store_true")
    args = parser.parse_args()
    if args.checkpoint:
        args.checkpoint.mkdir(exist_ok=True, parents=True)
    ext = [("V", i, c) for i, c in enumerate("CDE")]
    P.EXT = ext
    if args.method == "taylor":
        A.R.enable_scaled_angular()
    ordinary = tuple(map(A.barred, (A.R.R.g3, A.R.R.g4)))
    data = {}
    for part, source in A.relative_sources(False).items():
        if args.part and part != args.part:
            continue
        for seq in L.sequences(ordinary, 3):
            if sum(v.order for v in seq) > 3:
                continue
            name = "|".join(v.name for v in seq)
            if args.sequence and name != args.sequence:
                continue
            tag = "bose-" if args.bose_representative else ""
            saved = args.checkpoint / (f"{tag}{args.method}-{part}-{name.replace('|', '_')}.json") if args.checkpoint else None
            if saved and saved.exists():
                rows = json.loads(saved.read_text())
            else:
                ring_type, engine = ((L.P.PDRing, A.TaylorPole(3, 2)) if args.method == "taylor"
                                     else (P.Ring, P.Shifted(3, 2)))
                if args.bose_representative:
                    ring_type = fixed_external_order(ring_type)
                ring = ring_type(MD.Model, engine)
                ring.run(source, seq, ext, order=3)
                rows = {}
                for label, table in L.store_to_polys(ring.store, ext).items():
                    row = {c: v["pole"] for c, v in table.items() if v["pole"] != "0"}
                    if row:
                        rows[label] = row
                if args.bose_representative:
                    rows = restore_external_permutations(rows)
                if saved:
                    saved.with_suffix(".tmp").write_text(json.dumps(rows, indent=0) + "\n")
                    saved.with_suffix(".tmp").replace(saved)
            print(part, name, len(rows), sum(map(len, rows.values())), flush=True)
            data.update({f"{part} {name} :: {label}": row for label, row in rows.items()})
    args.output.write_text(json.dumps(data, indent=0) + "\n")

if __name__ == "__main__":
    main()
