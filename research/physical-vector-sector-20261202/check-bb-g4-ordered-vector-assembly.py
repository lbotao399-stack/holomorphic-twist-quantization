#!/usr/bin/env python3
"""Assemble exact master sums for the ordinary four-cubic vector pentagon."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

d=Path(__file__).resolve().parent
O=SourceFileLoader("ordered_vector",str(d/"ordered-bb-vector-cycle.py")).load_module()

def main():
    results=[]
    for j,colors in enumerate(O.C.PROBES[4]):
        rows=json.loads((d/"out"/f"bb-g4-ordered-vector-cycle-{j}.json").read_text())
        by_order={tuple(order):tuple(map(S.sympify,(pole,fin))) for order,rt,pole,fin in rows}
        assert len(rows)==len(by_order)==16
        for order,coeff in by_order.items():
            assert all(S.expand(x-y)==0 for x,y in zip(coeff,by_order[order[::-1]])),order
        p,f=map(S.expand,map(sum,zip(*by_order.values())))
        assert S.expand(f.coeff(S.Symbol("log_mu2"))-p)==0
        assert not any(str(t).startswith("pentagon_") for t in f.free_symbols)
        results.append([p,f])
        print(colors,"reflection pairs",len(by_order)//2,"barred pole",p,
              "box masters",sum(str(t).startswith("box_") for t in f.free_symbols),
              "triangle masters",sum(str(t).startswith("triangle_") for t in f.free_symbols),flush=True)
    assert [t[0] for t in results]==[-S.Rational(11,3),S.Rational(11,6),S.Rational(11,6)]
    inv=O.C.tests()[4]
    obs=inv*S.Matrix(results)
    vals=[S.Rational(11,24),S.Rational(11,24),-S.Rational(11,12)]
    universal=[{"pole":str(p),"barred_finite":str(f),"evanescent_finite":str(h),
                "unsubtracted_finite":str(S.expand(f+h))} for (p,f),h in zip(obs.tolist(),vals)]
    (d/"out/bb-g4-ordered-vector-assembly.json").write_text(json.dumps(universal,indent=1)+"\n")
    if (d/"out/bb-g4-ordinary-vector-pentagons-1122.json").exists():
        ds=json.loads((d/"out/bb-g4-ordinary-vector-pentagons-1122.json").read_text())
        grouped={}
        for order,rt,p,f in json.loads((d/"out/bb-g4-ordered-vector-cycle-0.json").read_text()):
            key=str(tuple(sorted(tuple(r) for r in rt)))
            p0,f0=grouped.get(key,(0,0))
            grouped[key]=(p0+S.sympify(p),f0+S.sympify(f))
        hits=[]
        for k in grouped.keys()|ds.keys():
            pair1,pair2=grouped.get(k,(0,0)),tuple(map(S.sympify,ds.get(k,["0","0"])))
            assert all(S.expand(x-y)==0 for x,y in zip(pair1,pair2)),k
            hits.append(k)
        print("Independent full Wick agreement for",len(hits),"route sets",flush=True)

if __name__=="__main__":
    main()
