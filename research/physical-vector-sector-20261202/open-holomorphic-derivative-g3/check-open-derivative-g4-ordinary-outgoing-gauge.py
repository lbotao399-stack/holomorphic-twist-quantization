#!/usr/bin/env python3
"""Independent parameter-space finite integral check on gauge outgoing routes."""
from itertools import combinations
from importlib.machinery import SourceFileLoader
from pathlib import Path
import argparse, json
import sympy as S
H=Path(__file__).resolve().parent
X=SourceFileLoader("outgoing_rigid",str(H/"replay-open-derivative-g4-ordinary-outgoing-gauge.py")).load_module()
I,F=X.J.I,X.F

def main():
    p=argparse.ArgumentParser()
    p.add_argument("archive",type=Path)
    p.add_argument("wick",type=Path)
    p.add_argument("receipt",type=Path)
    a=p.parse_args()
    arch=json.loads(a.archive.read_text())
    wick=[json.loads(r)[1] for r in a.wick.read_text().splitlines()]
    pol=X.grouped(wick)
    total=[]
    for size in range(3,6):
        rows=[r for r in arch["routes"] if len(r[0])==size and S.sympify(r[2])]
        if not rows:continue
        for rr,pole,fin,_,_ in (rows[0],rows[-1]):
            r=tuple(map(tuple,rr))
            coeff=tuple((e,str(z)) for e,z in sorted(pol[r][0].items()) if z)
            powers=I.moments(coeff,len(r))
            assert S.sympify(pole)==I.exact_pole(r,powers)
            u=tuple(dict.fromkeys(r))
            q={F.scalar_symbol(c):c for n in (3,4) if n<=len(u) for c in combinations(u,n)}
            f=S.sympify(fin)
            direct=lambda u,t:sum(I.integrate(u,t,42,1)[1].values())
            val=complex(f.subs(F.LOG,0).subs({z:direct(q[z],I.moments([((0,0,0,0),"1")],len(q[z])))
                    for z in f.free_symbols if z!=F.LOG},simultaneous=True))
            test=direct(r,powers)
            error=float(abs(test-val))
            assert error<1e-8,(r,error,test,val)
            total.append([r,error])
    a.receipt.write_text(json.dumps(total,indent=2)+"\n")
    print("Independently integrated finite samples:",len(total),"Max absolute error:",max(x[1] for x in total),flush=True)

if __name__=="__main__":main()
