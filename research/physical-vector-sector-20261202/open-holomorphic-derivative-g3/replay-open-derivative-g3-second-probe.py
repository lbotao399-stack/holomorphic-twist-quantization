#!/usr/bin/env python3
"""Independent noncommuting momentum and spin projection of the g^3 open source."""
import argparse
import json
import math
from importlib.machinery import SourceFileLoader
from pathlib import Path
from functools import lru_cache
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/f"{n}.py")).load_module()
IN=load("replay-open-derivative-g3-incoming-generic-probe")
I=load("integrate-open-derivative-barred-sectors")
O=IN.R
PROBES={
    "original":(O.COLOR,O.MOM,O.POL),
    "second":((1,2,1,1,3),((2,2,1,-1),(-1,1,2,0),(0,1,-1,2)),
              ((0,0,0,1),(1,0,1,0),(0,1,0,1))),
}

def probe(key):
    color,mom,pol=PROBES[key]
    assert np.linalg.matrix_rank(mom)==3
    assert all(np.any(np.array(mom)[[i for i in range(3) if bits>>i&1]].sum(axis=0)) for bits in range(1,8))
    assert all(np.linalg.matrix_rank((m,v))==2 for m,v in zip(mom[1:],pol[1:]))
    # The pinned engines expose module-level probe data. Configure both
    # their kinematics and the actual Majorana linear sewing, not merely
    # the displayed labels on their already evaluated form factors.
    O.COLOR=IN.COLOR=color
    O.MOM=IN.MOM=mom
    O.POL=IN.POL=pol
    ops=IN.G.L
    IN.RIGID_CARTESIAN=-2*(ops.MINV@np.array((*pol[0][2:],0,0)))
    a=S.Matrix(ops.A4).applyfunc(ops.num)
    u=a*S.Matrix(mom[0])
    IN.EULER=u[1]*pol[0][2]-u[0]*pol[0][3]
    return color,mom,pol

@lru_cache(None)
def master(routes):
    fam=I.moments([((0,0,0,0),"1")],len(routes))
    return sum(I.integrate(routes,fam,48,1)[1].values())

def validate(row,masters):
    errors=[0.,0.]
    n=0
    for group in row["records"].values():
        for v in group:
            routes=tuple(map(tuple,v["routes"]))
            p,f=map(S.sympify,(v["pole"],v["barred_finite"]))
            if len(set(routes))==1:
                assert p==f==0
                continue
            fam=I.moments(v["numerator"],len(routes))
            assert I.exact_pole(routes,fam)==p,(routes,v)
            val=[sum(I.integrate(routes,fam,48,mu)[1].values()) for mu in (1,2)]
            errors[0]=max(errors[0],abs(val[0]-complex(f.subs(O.M.LOG,0).xreplace(masters))))
            errors[1]=max(errors[1],abs(val[1]-val[0]-complex(p)*math.log(2)))
            n+=1
    assert max(errors)<1e-8,(errors,n)
    return dict(non_scaleless_groups=n,parameter_first_error=errors[0],scale_shift_error=errors[1])

def run(key,sector):
    c,m,p=probe(key)
    result={}
    if sector!="incoming":
        for name in ("rigid","gauge"):
            a,b=O.run(name),O.run(name,True)
            assert a["pole"]==b["pole"] and a["barred_finite"]==b["barred_finite"]
            hats=O.reference(name,c,m,p,hat=True)
            assert hats==O.reference(name,(*c[:3],c[4],c[3]),(m[0],m[2],m[1]),(p[0],p[2],p[1]),hat=True)
            a["explicit_hat_finite"]=str(hats)
            result["outgoing-"+name]=a
    if sector!="outgoing":
        for name in ("plain","connection","antifield"):
            result["incoming-"+name]=IN.run(name)
    masters={k:master(tuple(map(tuple,rr))) for k,rr in O.M.MASTER.items()}
    for name,row in result.items():
        row["validation"]=validate(row,masters)
        f=S.sympify(row["barred_finite"])
        h=S.sympify(row["explicit_hat_finite"])
        row["ordinary_finite_at_mu2_1"]=str(complex(f.subs(O.M.LOG,0).xreplace(masters)+h))
        print(name,"pole",row["pole"],"hat",h,"validation",row["validation"],flush=True)
    return {"probe":key,"colors":c,"momenta":m,"polarizations":p,"family":result,
            "scalar_master_routes":{str(k):v for k,v in O.M.MASTER.items()}}

def main():
    a=argparse.ArgumentParser()
    a.add_argument("dest",type=Path)
    a.add_argument("--probe",choices=PROBES,default="second")
    a.add_argument("--sector",choices=("incoming","outgoing","both"),default="both")
    a.add_argument("--compact",type=Path)
    args=a.parse_args()
    out=run(args.probe,args.sector)
    args.dest.write_text(json.dumps(out,indent=2)+"\n")
    if args.compact:
        for row in out["family"].values():
            for group in row["records"].values():
                for v in group:
                    del v["numerator"]
        args.compact.write_text(json.dumps(out,separators=(",",":"))+"\n")
if __name__=="__main__":main()
