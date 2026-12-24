#!/usr/bin/env python3
"""Reintegrate incoming groups by Feynman parameters; retain box and triangle coefficients."""
import json
import math
from pathlib import Path
import sys
from importlib.machinery import SourceFileLoader
import sympy as S

H=Path(__file__).resolve().parent
def local(name):
    return SourceFileLoader(name,str(H/(name+".py"))).load_module()
I=local("integrate-open-derivative-barred-sectors")

def main():
    r=json.loads(Path(sys.argv[1]).read_text())
    cache={}
    for k,rr in r["scalar_master_routes"].items():
        x=tuple(map(tuple,rr))
        p=I.moments([((0,0,0,0),"1")],len(x))
        _,f=I.integrate(x,p,48,1)
        cache[S.Symbol(k)]=sum(f.values())
    for name,v in r["family"].items():
        diffs=[0.,0.]
        n=0
        for rows in v["records"].values():
            for row in rows:
                routes=tuple(map(tuple,row["routes"]))
                if len(set(routes))==1:
                    assert row["pole"]==row["barred_finite"]=="0"
                    continue
                fam=I.moments(row["numerator"],len(routes))
                p=I.exact_pole(routes,fam)
                assert S.expand(p-S.sympify(row["pole"]))==0
                vals=[sum(I.integrate(routes,fam,48,mu)[1].values()) for mu in (1,2)]
                expected=complex(S.sympify(row["barred_finite"]).subs("log_mu2",0).xreplace(cache))
                diffs[0]=max(diffs[0],abs(vals[0]-expected))
                diffs[1]=max(diffs[1],abs(vals[1]-vals[0]-complex(p)*math.log(2)))
                n+=1
        assert max(diffs)<1e-8,(name,diffs)
        f=S.sympify(v["barred_finite"])
        count={k:sum(bool(f.coeff(s)) for s in cache if str(s).startswith(k)) for k in ("triangle","box")}
        z=complex(f.subs("log_mu2",0).xreplace(cache))
        a=S.sympify(v["explicit_hat_finite"])
        print(name,"non-scaleless groups",n,"max master/parameter and scale deviations",diffs,flush=True)
        print(name,"pole",v["pole"],"masters",count,"barred",z,"explicit hat",a,"ordinary",z+complex(a),flush=True)
if __name__=="__main__":main()
