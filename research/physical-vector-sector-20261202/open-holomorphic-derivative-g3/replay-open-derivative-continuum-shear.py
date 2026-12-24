#!/usr/bin/env python3
"""Raw polynomial certificate for the SU(3) active shear."""
import argparse
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
from itertools import chain
import json
import numpy as np
import sympy as S

d=Path(__file__).resolve().parent
M=SourceFileLoader("masters",str(d/"reduce-open-derivative-scalar-masters.py")).load_module()
U,Q,V=M.U,M.Q,M.V
root=d/"out/open-relative-continuum-shear"
s=S.Symbol("s",real=True)

def momenta(k):
    return np.array(((1,k,2,2*k),(0,1,0,2),(1,-1,1,0)))

def bound():
    def vertex(v):
        return max((len(t.mom_slots) for t in v.terms if not t.hat_mom),default=0)
    parts=[]
    for tag,ext,src,seq,mode in Q.A.W.work():
        if len(seq)+1 not in (3,4) or sum(v.order for v in seq)>(2 if tag in ("rigid","gauge") else 3):
            continue
        parts.append(len(seq)+1+sum(map(vertex,(src,*seq)))+int(mode=="antifield"))
    for tag,j,name,src,seq in U.work():
        parts.append(len(seq)+1+sum(map(vertex,(src,*seq)))+1)
    for which in ("Euler","rigid"):
        for _,options,_ in V.configs(which):
            for src,seq in options:
                parts.append(len(seq)+1+sum(map(vertex,(src,*seq)))+1+int(which=="rigid"))
    return max(parts)

def generate(k):
    root.mkdir(parents=True,exist_ok=True)
    (root/"source-shards").mkdir(exist_ok=True)
    dest=root/f"s-{k}.json"
    if dest.exists():
        return
    kins=momenta(k)
    results=defaultdict(lambda:defaultdict(lambda: S.Integer(0)))
    def add(mode,rt,terms,w):
        route=tuple(tuple(map(int,p)) for p in rt)
        for powers,value in terms:
            results[mode,route][tuple(powers)]+=S.sympify(value)*w

    for part,tab in Q.A.numerator_shards(root/"source-shards",k,kins):
        sign=-1 if part in ("rigid","gauge") else 1
        for rt,_,_,terms in tab:
            add(part,rt,terms,sign)
    for mode,j,name,src,seq in U.work():
        if mode!="rigid_plus": continue
        ring=U.G.Ring(U.ext,kins,"other-antifield")
        ring.phase=1j*sum(kins[0,n]*(U.M.C4@U.M.GAM[n])[j,2] for n in range(4))
        ring.run(src,seq,U.ext,order=3)
        for rt,graphs in ring.data.items():
            for _,coeffs in graphs.items():
                terms=[(p,str(U.G.L.num(v))) for p,v in coeffs.items() if abs(v)>1e-12]
                add(mode,rt,terms,1)
    q,p1,p2=kins
    mom=np.array((-q-p1,q,p1))
    for which in ("Euler","rigid"):
        ext=[(x,j,"ABC"[j]) for j,x in enumerate(("L" if which=="Euler" else "Vd","L","V"))]
        first=np.array((0,1,0,0)) if which=="Euler" else V.F.MD.f_part()[0].tensor@(-mom[0])
        pols=[first,np.array((0,0,1,0)),p1]
        sew=(-2*S.I*(k+1) if which=="Euler" else 2*S.I*(k+1))
        for fam,variants,weight in V.configs(which):
            for src,seq in variants:
                ring=V.BulkRing(mom,pols)
                ring.run(src,seq,ext,order=sum(v.order for v in seq))
                for rt,poly in ring.rows.items():
                    terms=[(j,str(V.L.num(v))) for j,v in poly.items() if abs(v)>1e-12]
                    add("bulk:"+which+"-"+fam,rt,terms,sew*weight)
    serial=[(tag,rt,[(p,str(S.expand(v))) for p,v in sorted(tab.items()) if S.expand(v)!=0])
            for (tag,rt),tab in sorted(results.items()) if any(S.expand(x)!=0 for x in tab.values())]
    temp=dest.with_suffix(".tmp")
    temp.write_text(json.dumps(serial)+"\n")
    temp.replace(dest)
    print(k,"nonzero aggregate routes",len(serial),flush=True)

def omitted(k):
    """Every previous candidate gauge/extra-lower integrand vanishes."""
    root.mkdir(parents=True,exist_ok=True)
    good=root/f"zero-{k}.json"
    if good.exists():
        return
    mom=momenta(k)
    q,p1,p2=mom
    ml=np.array((q+p1,p2,(0,0,0,0)))
    extlo=[("D",0,"C"),("V",1,"D")]
    count=[0,0]
    for mode,j,name,src,seq in U.work():
        if mode=="gauge":
            r=U.G.Ring(U.ext,mom,"other-antifield")
            r.phase=1j*sum(q[n]*(U.M.C4@U.M.GAM[n])[j,2] for n in range(4))
            r.run(src,seq,U.ext,order=3)
            assert all(U.G.L.num(v)==0 for a in r.data.values() for b in a.values() for v in b.values())
            count[0]+=1
        if sum(v.order for v in seq)<=2:
            r=U.Lower(extlo,ml,"other-antifield")
            r.polar=(None,np.array((1,0,0,1)),None)
            r.phase=sum(p1[n]*(U.M.C4@U.M.GAM[n])[j,2] for n in range(4))
            r.run(src,seq,extlo,order=2)
            assert all(U.G.L.num(v)==0 for b in r.data.values() for v in b.values())
            count[1]+=1
    good.write_text(json.dumps(count)+"\n")
    print(k,"zero upper gauge and lower additional sequence groups",count,flush=True)

def recover():
    n=bound()
    # Degree is bounded from the interaction and propagator momentum
    # slots before sampling. The final extra value is a check only.
    xs=list(range(-(n//2),n+1-(n//2)))
    ys=[]
    for k in (*xs,xs[-1]+1):
        p=root/f"s-{k}.json"
        generate(k)
        t=json.loads(p.read_text())
        ys.append({(tag,tuple(map(tuple,rt)),tuple(ex)):S.sympify(v)
                   for tag,rt,poly in t for ex,v in poly})
    tabs=defaultdict(list)
    for key in set().union(*(y.keys() for y in ys)):
        cs=[tab.get(key,S.Integer(0)) for tab in ys]
        pol=S.interpolate(list(zip(xs,cs)),s)
        if pol==0:
            assert cs[-1]==0,(key,cs)
            continue
        assert S.Poly(pol,s).degree()<=n
        assert S.expand(pol.subs(s,xs[-1]+1)-cs[-1])==0,(key,pol,cs[-1])
        tag,rt,ex=key
        tabs[tag,rt].append((ex,pol))
    print("Conservative numerator degree",n,"actual maximum",max(S.Poly(v,s).degree() for vals in tabs.values() for _,v in vals),"route groups",len(tabs),flush=True)
    serial=[(tag,rt,[(p,str(v)) for p,v in sorted(t)]) for (tag,rt),t in sorted(tabs.items())]
    (root/"reconstructed.json").write_text(json.dumps(serial,indent=0)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--node",type=int)
    p.add_argument("--range",action="store_true")
    p.add_argument("--omitted",action="store_true")
    a=p.parse_args()
    if a.range:
        n=bound(); print(" ".join(map(str,range(-(n//2),n+2-(n//2)))))
    elif a.node is not None:
        (omitted if a.omitted else generate)(a.node)
    else:
        recover()
