#!/usr/bin/env python3
"""Unpinched parameter check of the ordinary auxiliary-antifield triangles."""
from importlib.machinery import SourceFileLoader
from itertools import combinations,permutations
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
F=SourceFileLoader("aux_direct",str(H/"bmhv-five-route-master-probe.py")).load_module()
source=H/"out/bb-g2-ordinary-auxiliary-antifield-source.json"

def direct(routes,polynomial,n):
    r=np.array(routes)
    z,w=np.polynomial.legendre.leggauss(n)
    # Symmetric quadratic warp of the ordered simplex sector coordinates.
    t=(1+z)/2; den=t*t+(1-t)*(1-t)
    t,w=t*t/den,w*t*(1-t)/(den*den)
    a,b=np.meshgrid(t,t,indexing="ij")
    y=np.array([np.ones_like(a),a,a*b])
    d=y.sum(axis=0)
    x=y/d
    measure=a*np.outer(w,w)/d**3
    v=0j
    sx=S.symbols("x:4")
    calc=S.lambdify(sx,polynomial,"numpy")
    for perm in permutations(range(3)):
        r0=r[list(perm)]
        p=-np.einsum("ab,acd->bcd",r0,x)
        f=sum(F.sq(r0[i],r0[j])*x[i]*x[j] for i,j in combinations(range(3),2))
        v+=np.sum(measure*calc(*p)/f)
    return complex(v)

def main():
    values=[]
    for row in json.loads(source.read_text()):
        for q in row["packets"]:
            assert S.sympify(q["pole"])==S.sympify(q["explicit_hat_finite"])==0
            if not q["routes"]:continue
            assert len(q["routes"])==1
            rt,n=q["routes"][0]
            sx=S.symbols("x:4")
            P=sum(S.sympify(z)*S.prod(x**power for x,power in zip(sx,k)) for k,z in n)
            assert S.Poly(P,*sx).total_degree()==2
            assert S.expand(sum(S.diff(P,x,2) for x in sx))==0
            analytic=S.sympify(q["barred_finite"])
            ms={}
            for u in analytic.free_symbols:
                assert u.name.startswith("triangle_")
                ms[u]=F.integrate_direct(tuple(map(tuple,rt)),[(tuple([0]*4),"1")],46)
            v=complex(analytic.xreplace(ms))
            dv=[direct(rt,P,n) for n in (26,46)]
            err=abs(dv[-1]-v)
            assert err<2e-8,(row["momenta"],row["spin_component"],err,v,dv)
            print(row["spin_component"],q["cyclic_order"],v,dv,err,flush=True)
            values.append({"momentum":row["momenta"],"spin":row["spin_component"],"cyclic_order":q["cyclic_order"],
                           "reduced":[v.real,v.imag],"direct":[[t.real,t.imag] for t in dv],"difference":err})
    assert len(values)==8
    (H/"out/bb-g2-ordinary-auxiliary-source-direct.json").write_text(json.dumps(values,indent=1)+"\n")
if __name__=="__main__":main()
