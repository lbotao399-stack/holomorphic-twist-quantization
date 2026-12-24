#!/usr/bin/env python3
"""The nonlinear incoming source sewings at the second noncommuting probe."""
from pathlib import Path
from importlib.machinery import SourceFileLoader
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/f"{n}.py")).load_module()
P=load("replay-open-derivative-g3-second-probe")
T=load("check-open-derivative-g3-lower-hat")
N=T.P
N.G.COLOR,N.G.MOM,N.G.POL=P.PROBES["second"]

def main():
    rows=N.run()
    for name,n,mom,pol,sgn,colors in N.jobs():
        ans=[S.S.Zero,S.S.Zero]
        for tag,src,seq,ext in N.C.census(order=2,box_only=False,barred=False):
            if tag!=name:continue
            ring=T.Hat(mom,pol,sgn,colors)
            ring.run(src,seq,ext,order=2)
            ans=[S.expand(a+N.L.num(b)) for a,b in zip(ans,ring.results)]
        key=f"{name}-{n}"
        assert ans[0]==S.sympify(rows[key]["pole"]),(key,ans,rows[key]["pole"])
        rows[key]["explicit_hat_finite"]=str(ans[1])
        print(key,"explicit hat",ans[1],flush=True)
    total={k:str(S.expand(sum(S.sympify(v[k]) for v in rows.values())))
           for k in ("pole","barred_finite","explicit_hat_finite")}
    print("lower subtotal",total,flush=True)
    (H/"out/open-relative-g3-second-probe-lower.json").write_text(json.dumps(dict(rows=rows,total=total),indent=2)+"\n")

if __name__=="__main__":main()
