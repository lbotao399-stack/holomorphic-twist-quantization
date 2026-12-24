#!/usr/bin/env python3
"""Incoming minus-gaugino-antifield/vector UV pole feeding the cubic Ward image."""
import argparse
import importlib.util
import json
from pathlib import Path

d = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("incoming", d / "replay-open-derivative-antifield-incoming.py")
A = importlib.util.module_from_spec(spec)
spec.loader.exec_module(A)
L, B, MD, P = A.L, A.B, A.MD, A.P
ext = [("D",0,"C"),("V",1,"D")]

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("method", choices=("taylor","simplex"))
    parser.add_argument("output", type=Path)
    parser.add_argument("--hat-local",action="store_true")
    a = parser.parse_args()
    P.EXT = ext
    if a.method == "taylor":
        A.R.enable_scaled_angular()
    vertices = (A.R.R.g3,A.R.R.g4)
    ordinary = vertices if a.hat_local else tuple(map(A.barred,vertices))
    table = {}
    for loc in ("source","bulk"):
        for kind,src in A.relative_sources(loc=="source").items():
            for seq in L.sequences(ordinary,2,extra=None if loc=="source" else A.rigid_vertex()):
                if sum(v.order for v in seq)>2:
                    continue
                ring = (L.P.PDRing(MD.Model,(B.Engine if a.hat_local else A.TaylorPole)(2,2)) if a.method=="taylor"
                        else P.Ring(MD.Model,P.Shifted(2,2)))
                ring.run(src,seq,ext,order=2)
                for g,rows in L.store_to_polys(ring.store,ext).items():
                    item = "fin" if a.hat_local else "pole"
                    nonzero = {ck: v[item] for ck,v in rows.items() if v[item] != "0"}
                    if nonzero:
                        table[f"{loc} {kind} {'|'.join(v.name for v in seq)} :: {g}"] = nonzero
    a.output.write_text(json.dumps(table,indent=0)+"\n")
    print(len(table),sum(map(len,table.values())))

if __name__ == "__main__":
    main()
