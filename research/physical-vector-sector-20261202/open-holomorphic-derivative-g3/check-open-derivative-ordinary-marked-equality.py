#!/usr/bin/env python3
"""Compare the exact ordinary Ward difference and marked local amplitude."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import sympy as S

d=Path(__file__).resolve().parent
U=SourceFileLoader("plus",str(d/"check-open-derivative-additional-antifields.py")).load_module()
C=U.C.A.C

def run():
    rational={}
    for line in (d/"open-derivative-scalar-masters-validation.txt").read_text().splitlines():
        if "ordinary barred source plus ordinary barred cubic and full quadratic bulk" in line:
            a,_,v=line.partition(" ordinary barred source plus ordinary barred cubic and full quadratic bulk ")
            rational[int(a)]=S.sympify(v)
    assert set(rational)=={-1,0,1,2}
    hh=C.hats(d/"out",None,C.P.substitutions(U.G.SAMPLES[0])[1])
    marked=C.mark(d/"out")
    for s in (-1,0,1,2):
        k=((1,s,2,2*s),(0,1,0,2),(1,-1,1,0))
        sub,_=C.P.substitutions(k)
        hats={k:S.nsimplify(x.xreplace(sub)) for k,x in hh.items()}
        src=sum(hats[k] for k in ("plain","connection","anti"))-hats["rigid"]-hats["gauge"]
        # Additional plus and gauge-antifield explicit hatted packets
        # have zero projected residues, independently replayed.
        assert f"s {s} new source hat 0" in (d/"open-derivative-plus-hat-local-validation.txt").read_text()
        assert (d/"open-derivative-gauge-antifield-hat-local-validation.txt").read_text().count("families 0")==2
        assert (d/"open-derivative-lower-additional-hats-validation.txt").read_text().count("result 0")==3
        # Euler (two cubic families, raw 3i each) after multiplying by
        # the previous independently validated i(a-b)F_2/2 sewing.
        hats_vertex=0
        for row in (d/"bmhv-ordinary-cubic-bulk-projection-validation.txt").read_text().splitlines():
            if row.startswith(f"{s} "):
                h=S.sympify(row.split(" explicit_hat ")[1])
                hats_vertex+=h*(-2*S.I*(s+1) if row.split()[1]=="Euler" else 2*S.I*(s+1))
        assert hats_vertex==12*(s+1)
        total=S.expand(rational[s]+src+hats_vertex)
        m=S.nsimplify(marked.xreplace(sub))
        assert S.expand(total-m)==0
        print(s,rational[s],src,hats_vertex,total,m,flush=True)
    print("Exact ordinary-to-marked equality at every node",flush=True)

if __name__=="__main__":
    run()
