#!/usr/bin/env python3
"""Direct ordinary incoming three-vector pole, with independent exterior jets."""
import argparse
from ast import literal_eval
from collections import defaultdict
from itertools import permutations
import hashlib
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

def partial_wick_ring(ring_type, representative, shard, hat_local=False):
    class Representative(ring_type):
        def evaluate(self, terms, legs, lines, assign, externals, results):
            if hat_local and not any(terms[i].slots[j].hat for line in lines for i,j in line):
                return
            if representative and tuple(assign[k] for k in sorted(assign)) != (0, 1, 2):
                return
            if shard:
                index, size = shard
                key = repr((tuple(t.name for t in terms), tuple(legs), tuple(sorted(assign.items()))))
                bucket = int.from_bytes(hashlib.sha256(key.encode()).digest()[:8], "big") % size
                if bucket != index:
                    return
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
    parser.add_argument("--wick-shard", nargs=2, type=int, metavar=("INDEX","COUNT"))
    parser.add_argument("--hat-local", action="store_true", help="finite term from explicit hatted vector contractions")
    args = parser.parse_args()
    if args.wick_shard and not (0 <= args.wick_shard[0] < args.wick_shard[1]):
        parser.error("require 0 <= INDEX < COUNT")
    if args.checkpoint:
        args.checkpoint.mkdir(exist_ok=True, parents=True)
    ext = [("V", i, c) for i, c in enumerate("CDE")]
    P.EXT = ext
    if args.method == "taylor":
        A.R.enable_scaled_angular()
    vertices = (A.R.R.g3, A.R.R.g4)
    ordinary = vertices if args.hat_local else tuple(map(A.barred, vertices))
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
            tag = "hat-" if args.hat_local else ""
            if args.bose_representative:
                tag += "bose-"
            if args.wick_shard:
                i,n = args.wick_shard
                tag += f"shard-{i}-of-{n}-"
            saved = args.checkpoint / (f"{tag}{args.method}-{part}-{name.replace('|', '_')}.json") if args.checkpoint else None
            if saved and saved.exists():
                rows = json.loads(saved.read_text())
            else:
                ring_type, engine = ((L.P.PDRing, (A.B.Engine if args.hat_local else A.TaylorPole)(3, 2)) if args.method == "taylor"
                                     else (P.Ring, P.Shifted(3, 2)))
                if args.bose_representative or args.wick_shard or args.hat_local:
                    ring_type = partial_wick_ring(ring_type, args.bose_representative, args.wick_shard, args.hat_local)
                ring = ring_type(MD.Model, engine)
                ring.run(source, seq, ext, order=3)
                rows = {}
                for label, table in L.store_to_polys(ring.store, ext).items():
                    if args.hat_local:
                        assert all(v["pole"] == "0" for v in table.values())
                    entry = "fin" if args.hat_local else "pole"
                    row = {c: v[entry] for c, v in table.items() if v[entry] != "0"}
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
