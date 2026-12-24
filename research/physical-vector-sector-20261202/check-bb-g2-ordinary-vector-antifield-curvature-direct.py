#!/usr/bin/env python3
"""Compare the projected rational master result against unpinched integration."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
from collections import Counter
from itertools import combinations, permutations
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
F=SourceFileLoader("direct_vector_antifield",str(H/"bmhv-five-route-master-probe.py")).load_module()
O=H/"out"
vector=json.loads((O/"bb-g2-ordinary-vector-antifield-curvature-sewing.json").read_text())
data=json.loads((O/"bb-g2-ordinary-auxiliary-antifield-source.json").read_text())
aux={(tuple(map(tuple,r["momenta"])),r["spin_component"]):r for r in data}
def direct(routes, terms, n):
    counts=Counter(routes); rows=list(counts)
    x=S.symbols("x:4")
    p=S.expand(sum(S.sympify(z)*S.prod(t**v for t,v in zip(x,k)) for k,z in terms))
    lap=lambda z:S.expand(sum(S.diff(z,t,2) for t in x))
    l=lap(p)
    assert lap(l)==0  # The only nominal UV pole is this exact quartic trace.
    a,b=S.lambdify(x,p,"numpy"),S.lambdify(x,l/4,"numpy")
    t,w=np.polynomial.legendre.leggauss(n); t=(t+1)/2
    den=t*t+(1-t)*(1-t); t,w=t*t/den,w*t*(1-t)/den**2
    u,v=np.meshgrid(t,t,indexing="ij")
    y=np.array([np.ones_like(u),u,u*v]); d=y.sum(axis=0); y=y/d
    m=u*np.outer(w,w)/d**3
    acc=0j
    for order in permutations(rows):
        r=np.array(order); p=-np.einsum("ab,acd->bcd",r,y)
        mass=sum(F.sq(r[i],r[j])*y[i]*y[j] for i,j in combinations(range(3),2))
        repeated=next(j for j,key in enumerate(order) if counts[key]==2)
        acc+=np.sum(m*y[repeated]*(a(*p)/mass**2+b(*p)/mass))
    return complex(acc)

seen=[]
relations=[]
for r in vector:
    key=tuple(map(tuple,r["momenta"])),r["spin"]
    assert S.sympify(r["pole"])==S.sympify(r["explicit_hat_finite"])==0
    if r["curvature_spin"]==0:
        related=S.sympify(aux[key]["ordinary_primitive_finite"])
        assert S.expand(2*S.sympify(r["barred_finite"])-related)==0
        relations.append({"momenta":r["momenta"],"spin":r["spin"],"twice_vector_equals_auxiliary":True})
    for part in r["routes"]:
        rt=tuple(map(tuple,part["route"]))
        distinct=tuple(sorted(set(rt)))
        assert len(rt)==4 and len(distinct)==3
        n=[(tuple(k),z) for k,z in part["numerator"]]
        assert max(sum(k) for k,_ in n)<=4
        val=S.sympify(part["barred_finite"])
        m=F.scalar_symbol(distinct)
        assert val.free_symbols<={m}
        target=complex(val.xreplace({m:F.integrate_direct(distinct,[((0,0,0,0),"1")],45)}))
        v=[direct(rt,n,j) for j in (28,48)]
        delta=abs(v[-1]-target)
        assert delta<3e-6,(key,r["curvature_spin"],delta,v,target)
        seen.append({"momenta":r["momenta"],"spin":r["spin"],"curvature_spin":r["curvature_spin"],
                     "routes":rt,"reduced":[target.real,target.imag],
                     "direct":[[z.real,z.imag] for z in v],"difference":delta})
assert len(relations)==8 and seen
out={"orientation":"linear curvature at vector momentum -q, before BV variation sign",
     "plus_relations":relations,"independent_integral_count":len(seen),
     "max_integration_difference":max(r["difference"] for r in seen),"quadrature":seen}
(O/"bb-g2-ordinary-vector-antifield-curvature-direct.json").write_text(json.dumps(out,indent=1)+"\n")
print(out["independent_integral_count"],out["max_integration_difference"])
