#!/usr/bin/env python3
"""Two independent integrations of the additional upper hats at the second probe."""
from pathlib import Path
from importlib.machinery import SourceFileLoader
import sympy as S
import json

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/f"{n}.py")).load_module()
P=load("replay-open-derivative-g3-second-probe")
F=load("check-open-derivative-g3-upper-hats-simplex")
R=F.R
R.G.COLOR,R.G.MOM,R.G.POL=P.PROBES["second"]

def main():
    data={}
    for name in R.U.FAMILIES:
        pole,hat=S.S.Zero,S.S.Zero
        groups=0
        for src,seq,ext,j,mm,pp,sgn,colors in R.configurations(name):
            native=R.Hat(mm,pp,sgn,colors)
            native.run(src,seq,ext,order=3)
            a=list(map(R.exact,native.results))
            independent=F.Ring(mm,pp,sgn,colors)
            independent.run(src,seq,ext,order=3)
            b=independent.integrate()
            assert a==b,(name,j,[x.name for x in seq],a,b)
            pole+=a[0]
            hat+=a[1]
            groups+=1
        data[name]=dict(pole=str(pole),explicit_hat_finite=str(hat),runs=groups)
        print(name,groups,pole,hat,flush=True)
    print("marked comparison target only:",R.marked_projection(),flush=True)
    (H/"out/open-relative-g3-second-probe-hats.json").write_text(json.dumps(data,indent=2)+"\n")
if __name__=="__main__":main()
