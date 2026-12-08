#!/usr/bin/env python3
"""Reintegrate route groups independently and show the incoming-minus-outgoing subtotal."""
import argparse
import json
from pathlib import Path
from importlib.machinery import SourceFileLoader
import sympy as S

H=Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name,str(H/f"{name}.py")).load_module()
I=load("integrate-open-derivative-barred-sectors")
W=load("replay-open-derivative-g3-additional-upper")

def main():
    p=argparse.ArgumentParser()
    p.add_argument("folder",type=Path)
    p.add_argument("summary",type=Path)
    p.add_argument("--incoming",type=Path,default=H/"out/open-relative-g3-incoming-generic-probe-amplitudes.json")
    p.add_argument("--outgoing",type=Path,default=H/"out/open-relative-g3-outgoing-generic-probe-amplitudes.json")
    a=p.parse_args()
    allm=[S.S.Zero,S.S.Zero]
    ans={}
    for name in W.FAMILIES:
        src=json.loads((a.folder/f"{name}.json").read_text())
        masters={}
        for k,r in src["scalar_master_routes"].items():
            rt=tuple(map(tuple,r))
            fam=I.moments([((0,0,0,0),"1")],len(rt))
            masters[S.Symbol(k)]=sum(I.integrate(rt,fam,48,1)[1].values())
        err=0.
        for row in src["records"]:
            routes=tuple(map(tuple,row["routes"]))
            fam=I.moments(row["numerator"],len(routes))
            p=I.exact_pole(routes,fam)
            assert S.expand(p-S.sympify(row["pole"]))==0,(name,routes,row["pole"],p)
            z=sum(I.integrate(routes,fam,48,1)[1].values())
            w=complex(S.sympify(row["finite"]).subs("log_mu2",0).xreplace(masters))
            err=max(err,abs(z-w))
        assert err<1e-8,(name,err)
        vals=list(map(S.sympify,(src["pole"],src["barred_finite"])))
        ans[name]={"pole":str(vals[0]),"barred_finite":str(vals[1]),
                   "barred_at_mu2_1":str(complex(vals[1].subs("log_mu2",0).xreplace(masters))),
                   "groups":len(src["records"]),"integration_max_error":float(err)}
        for j,v in enumerate(vals):allm[j]+=v
        print(name,"groups",ans[name]["groups"],"pole",vals[0],"independent finite deviation",err,flush=True)
    for file,sign in ((a.incoming,1),(a.outgoing,-1)):
        for r in json.loads(file.read_text())["family"].values():
            for j,k in enumerate(("pole","barred_finite")):allm[j]+=sign*S.sympify(r[k])
    total=list(map(S.expand,allm))
    assert not any(str(x).startswith("box_") for x in total[1].free_symbols)
    assert total[1].coeff(S.Symbol("log_mu2"))==total[0]
    print("barred upper incoming minus outgoing: pole",total[0],"scalar box coefficients all zero",flush=True)
    a.summary.write_text(json.dumps({"additional":ans,"subtotal":dict(pole=str(total[0]),barred_finite=str(total[1]))},indent=2)+"\n")
if __name__=="__main__":
    main()
