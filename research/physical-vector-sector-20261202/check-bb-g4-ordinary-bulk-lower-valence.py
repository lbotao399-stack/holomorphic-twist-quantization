#!/usr/bin/env python3
"""Ordinary cubic and quadratic bulk graphs sewn to nonlinear tree bb."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import combinations,permutations,product
from math import prod
from pathlib import Path
import json
import numpy as np
import sympy as S
d=Path(__file__).resolve().parent
J=SourceFileLoader("nonlinear_lower",str(d/"check-bb-g4-ordinary-lower-finite.py")).load_module()
E,B,C,M,L,F=J.E,J.B,J.E.C,J.M,J.L,J.F
P,V,COLOR=J.P,J.V,J.C
Z=S.Integer(0)
fpart=M.f_part
sourceFF=C.A.contract_source(M.product(fpart("A"),fpart("B"),"ff"))
sourceD=B.Term([B.Slot("D","r")],np.array(2*M.KS),colour=[("d","r","B")],name="minus_antifield")
sourceFD=C.A.contract_source(M.product(fpart("A"),[sourceD],"fd"))
BASIS=np.eye(4,dtype=int)

def tree(src,slots,mom,pol,col,order):
    z=0j
    for t in src.terms:
        if t.order!=order or len(t.slots)!=len(slots):continue
        assert not t.hat_mom and not any(x.hat for x in t.slots)
        for p in permutations(range(len(slots))):
            if any(s.f!=slots[j] for s,j in zip(t.slots,p)):continue
            cs={s.col:col[j] for s,j in zip(t.slots,p)}
            labels=sorted({x for r in t.colour for x in (r[1:] if r[0]=="d" else r)}-cs.keys())
            w=0
            for a in product((1,2,3),repeat=len(labels)):
                c=cs|dict(zip(labels,a))
                w+=prod(int(c[r[1]]==c[r[2]]) if r[0]=="d" else C.structure(*(c[x] for x in r))
                        for r in t.colour)
            if not w:continue
            k=t.tensor
            for s,j in zip(t.slots,p):
                if s.axis():k=np.tensordot(k,pol[j],axes=(0,0))
            for j in t.mom_slots:k=np.tensordot(k,mom[p[j]],axes=(0,0))
            z+=w*k
    return L.num(z)

def vary(spectators,adj):
    active=tuple(j for j in range(4) if j not in spectators)
    Q=sum(P[j] for j in active)
    m=(Q,*[P[j] for j in spectators])
    n=len(m);order=n-2
    col=(adj,*[COLOR[j] for j in spectators])
    tail=[V[j] for j in spectators]
    pp=tuple(-tree(sourceFF,("V",)*n,m,(e,*tail),col,order) for e in BASIS)
    d0=tree(sourceFD,("D",)+("V",)*(n-1),m,(np.zeros(4),*tail),col,order)
    return d0,pp

def calibrate():
    for j in (1,2,3):
        d0,w=vary((j,),COLOR[j])
        r0,pp,ext,fac=E.project(j,P,V,"Euler")
        assert d0==fac,(j,d0,fac)
        r0,pp,ext,fac=E.project(j,P,V,"rigid")
        assert w==tuple(L.num(x*complex(fac)) for x in pp[j]),(j,w,fac,pp[j])
    print("Independent nonlinear tree engine reproduces all three linear source projections in both channels.",flush=True)

def integrate(mom,pol,ext,name,factor):
    raw=defaultdict(lambda:defaultdict(lambda:Z))
    polehat=Z
    poleref=Z
    n=len(mom)
    sites=hatsites=0
    for src,seq,w in E.configurations(name,n):
        r=E.Bulk(mom,np.array(pol,complex),ext,0,False)
        r.run(E.T.select(src),tuple(map(E.T.select,seq)),ext,order=sum(v.order for v in seq))
        for key,row in r.rows.items():
            for k,z in row.items():raw[key][k]+=factor*w*L.num(z)
        h=J.Local(mom,np.array(pol,complex),ext)
        h.run(src,seq,ext,order=sum(v.order for v in seq))
        sites+=r.sites
        hatsites+=h.sites
        poleref+=factor*w*L.num(h.pole)
        polehat+=factor*w*L.num(h.hatfin)
    result=Z,Z
    for rt,row in raw.items():
        terms=[(k,S.expand(z)) for k,z in sorted(row.items()) if z]
        if not terms:continue
        sub=F.reduce(rt,terms)
        result=tuple(S.expand(a+b) for a,b in zip(result,sub))
    assert result[0]==S.expand(poleref),(name,mom,result[0],poleref)
    assert S.expand(result[1].coeff(F.LOG)-result[0])==0
    return {"pole":str(result[0]),"barred_finite":str(result[1]),"explicit_hat_finite":str(S.expand(polehat)),
            "barred_wick_assignments":sites,"local_wick_assignments":hatsites}

def main():
    calibrate()
    output={}
    for n in (2,3):
        for S0 in combinations((1,2,3),n):
            act=tuple(j for j in range(4) if j not in S0)
            name="".join(map(str,S0))
            mom=np.array((-sum(P[i] for i in act),*[P[i] for i in act]))
            for adj in (1,2,3):
                t0,v0=vary(S0,adj)
                col=(adj,*[COLOR[i] for i in act])
                w=C.structure(*col) if len(col)==3 else int(col[0]==col[1])
                if not w:continue
                for field,term in (("Euler",t0),("rigid",v0)):
                    if field=="Euler":
                        if not term:continue
                        pol=(BASIS[1],*[V[j] for j in act]);factor=w*term
                    else:
                        if not any(term):continue
                        pol=(term,*[V[j] for j in act]);factor=S.Integer(w)
                    species=("L" if field=="Euler" else "Vd","L")+("V",)*(len(mom)-2)
                    ext=[(s,j,C.SYMBOLS[j]) for j,s in enumerate(species)]
                    result=integrate(mom,pol,ext,field,factor)
                    key=f"{name}-{field}-{adj}"
                    output[key]={"tree":str(t0) if field=="Euler" else list(map(str,v0)),"color_factor":w}|result
                    print(key,output[key]["tree"],"pole",result["pole"],"hat",result["explicit_hat_finite"],flush=True)
    p,h,z=map(S.expand,(sum(S.sympify(r[k]) for r in output.values()) for k in ("pole","explicit_hat_finite","barred_finite")))
    out={"sewings":output,"pole":str(p),"explicit_hat_finite":str(h),"barred_finite":str(z)}
    (d/"out/bb-g4-bulk-lower-valence-finite.json").write_text(json.dumps(out,indent=1)+"\n")
    print("Lower valence bulk totals",p,h,flush=True)

if __name__=="__main__":main()
