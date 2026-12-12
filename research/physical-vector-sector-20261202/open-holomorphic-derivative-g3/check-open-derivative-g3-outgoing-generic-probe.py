#!/usr/bin/env python3
"""Independent parameter-first validation of the ordinary barred form factors."""
from pathlib import Path
from importlib.machinery import SourceFileLoader
import json
import sys
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/f"{n}.py")).load_module()
I=load("integrate-open-derivative-barred-sectors")
R=load("replay-open-derivative-g3-outgoing-generic-probe")

def main():
    r=json.loads(Path(sys.argv[1]).read_text())
    scal={}
    for k,rr in r["scalar_master_routes"].items():
        x=tuple(map(tuple,rr))
        p=I.moments([((0,0,0,0),"1")],len(x))
        _,g=I.integrate(x,p,42,1)
        scal[S.Symbol(k)]=sum(g.values())
    for name, family in r["family"].items():
        pmax,fmax,n,maxrepeated=0.,0.,0,0
        for group in family["records"].values():
            for row in group:
                routes=tuple(map(tuple,row["routes"]))
                if len(set(routes))==1:
                    assert row["pole"]==row["barred_finite"]=="0"
                    continue
                maxrepeated=max(maxrepeated,len(routes)-len(set(routes)))
                fam=I.moments(row["numerator"],len(routes))
                p=I.exact_pole(routes,fam)
                assert S.expand(p-S.sympify(row["pole"]))==0,(name,row["vertices"],p,row["pole"])
                _,f=I.integrate(routes,fam,44,1)
                _,f2=I.integrate(routes,fam,44,2)
                val=sum(f.values())
                expected=complex(S.sympify(row["barred_finite"]).subs(R.M.LOG,0).xreplace(scal))
                import math
                pmax=max(pmax,abs(sum(f2.values())-val-complex(p)*math.log(2)))
                fmax=max(fmax,abs(val-expected))
                n+=1
        assert pmax<1e-8 and fmax<1e-8,(name,pmax,fmax)
        hat=R.reference(name,R.COLOR,R.MOM,R.POL,hat=True)
        value=complex(S.sympify(family["barred_finite"]).subs(R.M.LOG,0).xreplace(scal))
        print(name,"independently integrated groups",n,"repeated routes",maxrepeated,
              "scale deviation",pmax,"master vs parameter max deviation",fmax,flush=True)
        print(name,"barred finite at mu^2=1",value,"explicit hat finite from independent table",hat,
              "ordinary finite",value+complex(hat),flush=True)
if __name__=="__main__":main()
