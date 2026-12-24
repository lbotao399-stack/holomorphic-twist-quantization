#!/usr/bin/env python3
"""Cross-check actual bulk maximal-cut coefficients with full tensor reduction."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S
d=Path(__file__).resolve().parent
Q=SourceFileLoader("quartic_bulk",str(d/"check-bb-g4-ordinary-bulk-endpoints.py")).load_module()
record=[]
for j in (1,2,3):
    for kind in ("Euler","rigid"):
        p=d/"out"/f"bb-g4-bulk-endpoint-{j}-{kind}.raw.json"
        a=json.loads(p.read_text())
        for rt,poly in a:
            rt=tuple(map(tuple,rt))
            rt=(Q.ZERO,)*rt.count(Q.ZERO)+tuple(v for v in rt if v!=Q.ZERO)
            box=Q.F.scalar_symbol(tuple(dict.fromkeys(rt)))
            terms=tuple((tuple(k),z) for k,z in poly)
            cut=Q.Q.cut(rt,terms)
            if not cut:continue
            pole,fin=Q.F.reduce(rt,terms)
            reduced=S.expand(fin).coeff(box)
            assert S.expand(cut-reduced)==0,(j,kind,rt,cut,reduced)
            record.append({"spectator":j,"channel":kind,"routes":rt,"box":str(box),"exact_coefficient":str(cut)})
            print(j,kind,box,cut,flush=True)
            break
        else:raise AssertionError((j,kind,"no nonzero representative"))
(d/"out/bb-g4-endpoint-cut-vs-reduction.json").write_text(json.dumps(record,indent=1)+"\n")
