#!/usr/bin/env python3
"""Direct incoming five-cubic vector ring at the fixed open-color BMHV probe."""
from collections import defaultdict
from itertools import permutations, product
from functools import lru_cache
from math import comb, prod
from pathlib import Path
import argparse, json
import numpy as np
import sympy as S
from importlib.machinery import SourceFileLoader

H = Path(__file__).resolve().parent
P = SourceFileLoader("ordinary_vector", str(H / "replay-open-derivative-g4-ordinary-vector-pentagons.py")).load_module()
F = P.F
Z = (0,)*4

def settings(order):
    mom, pol, colors = P.R.settings(order)
    return mom, (P.W.M.QV_bar_spinor() @ pol[0], *pol[1:]), colors

def linearize(routes):
    """Find a constant unit combination of complete d-dimensional denominators."""
    if len(routes) < 5:
        return ()
    kernel = S.Matrix([[1]*len(routes), *map(list, zip(*routes))]).nullspace()
    squares = [F.sq(r,Z) for r in routes]
    for v in kernel:
        d = v.dot(squares)
        if d:
            c = tuple(v/d)
            assert sum(c) == 0
            assert all(sum(x*y for x,y in zip(c,row)) == 0 for row in zip(*routes))
            assert sum(x*y for x,y in zip(c,squares)) == 1
            return c
    if kernel:
        raise ValueError(("No constant affine denominator pinch", routes))
    return ()

@lru_cache(None)
def translated_monomial(k,origin):
    return tuple((j, mul) for j in product(*(range(t+1) if p else (t,) for t,p in zip(k,origin)))
                 if (mul:=prod(comb(a,b)*(-p)**(a-b) for a,b,p in zip(k,j,origin))))

def canonical(routes,num):
    """Use the lexicographically least routed denominator as origin."""
    origin=min(routes)
    routes=tuple(sorted(tuple(x-y for x,y in zip(q,origin)) for q in routes))
    out=defaultdict(lambda:S.QQ_I.zero)
    for k,z in num:
        g=S.QQ_I.from_sympy(z)
        for j,f in translated_monomial(k,origin):
            out[j]+=g*f
    return routes, [(k,S.QQ_I.to_sympy(v)) for k,v in sorted(out.items()) if v]

def pack(d):
    return [[k,str(x)] for k,x in sorted(d.items()) if x]

def group(raw, pinch):
    out=defaultdict(lambda:defaultdict(lambda:S.S.Zero))
    for route,num in raw.items():
        for r,c in ([(route[:i]+route[i+1:],w) for i,w in enumerate(linearize(route)) if w]
                    if pinch else [(route,S.S.One)]):
            key,new=canonical(r,num)
            for k,v in new:
                out[key][k]+=c*v
    return {r:[(k,S.expand(v)) for k,v in sorted(p.items()) if v] for r,p in out.items() if any(p.values())}

@lru_cache(None)
def dirichlet_second(routes):
    n=len(routes)
    q=S.Matrix(routes)
    v=q.T*S.ones(n,1)
    second=(v*v.T+q.T*q)/(n*(n+1))
    avg_delta=sum(F.sq(r,Z) for r in routes)/S.Integer(n)-S.trace(second)
    return second,avg_delta

def combine_local(raw,hat):
    out={}
    for routes,num in raw.items():
        n=len(routes)
        rank=2*n-4
        p=[sum(x)/S.Integer(n) for x in zip(*routes)]
        ang=P.hat_angular if hat else P.angular
        x=y=S.S.Zero
        for k,z in num:
            if hat and not k[-1]:
                continue
            j=sum(k)
            assert j<=rank+2,(routes,k)
            if j==rank:
                x+=z*ang(k)
                y+=z*ang(k)
            elif j==rank+1:
                x-=2*n*z*sum(q*ang(P.increment(k,i)) for i,q in enumerate(p))
                y-=z*sum(q*v*ang(tuple(x-(i==j) for i,x in enumerate(k)))
                         for j,(q,v) in enumerate(zip(p,k[:4])) if v)
            elif j==rank+2:
                assert not hat
                q2=sum(F.sq(r,Z) for r in routes)
                x-=z*q2*ang(k)
                for i in range(4):
                    for j in range(4):
                        c=(n*p[i])*(n*p[j])+sum(q[i]*q[j] for q in routes)
                        if c:
                            x+=2*z*c*ang(P.increment(P.increment(k,i),j))
                second,avg_delta=dirichlet_second(routes)
                y-=z*n*avg_delta*ang(k)
                for i in range(4):
                    for j in range(4):
                        if k[i] and k[j]>(i==j):
                            low=tuple(v-(h==i)-(h==j) for h,v in enumerate(k))
                            y+=z*second[i,j]*k[i]*(k[j]-(i==j))*ang(low)/2
        assert S.expand(x-y)==0,(routes,x,y)
        out[routes]=S.expand(x)
    return out

def wick_one(chosen):
    """Raw source and gauge-action Wick slots, not the matrix-chain vertices."""
    mom,pol,c=settings(5)
    ext=tuple(("V",j,"CDEFG"[j]) for j in range(5))
    srcs=P.W.G.P.F.relative_sources(False)
    vv=P.W.G.P.F.barred(P.W.G.P.F.R.R.g3)
    v=P.B.Vertex(vv.name,[t for t in vv.terms if not any(s.hat for s in t.slots)],vv.order)
    ring=P.VectorRing(mom,pol,c,chosen)
    for src in srcs.values():
        for t in src.terms:
            if t.order or len(t.slots)!=2 or any(s.hat for s in t.slots):
                continue
            for ts in product(*[[t],*[v.terms for _ in range(5)]]):
                for row in product(*[P.slots(z) for z in ts]):
                    legs=tuple((a,b) for a,b,_ in row)
                    free=tuple((i,j) for i,(_,_,ks) in enumerate(row) for j in ks)
                    ring.emit(ts,legs,ext,free)
    return ({r:[(k,P.R.M.R.dyadic(z)) for k,z in sorted(p.items()) if z]
             for r,p in ring.rows.items() if any(p.values())}, ring.counts)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("dest",type=Path)
    parser.add_argument("--wick",action="store_true")
    a=parser.parse_args()
    P.settings=settings
    raw=P.matrix_chain(5)
    print("barred chains",len(raw),flush=True)
    full=P.matrix_chain(5,hat=True)
    bars={p:[(k[:-1],v) for k,v in row if k[-1]==0] for p,row in full.items()}
    assert {p:row for p,row in bars.items() if row}==raw
    print("matched full BMHV and barred chains",flush=True)
    cones=group(raw,False)
    reduced=group(cones,True)
    print("pinched",len(reduced),flush=True)
    poles=combine_local(raw,False)
    hatfinite=combine_local(full,True)
    reduced_poles=combine_local(reduced,False)
    sums=[S.expand(sum(d.values())) for d in (poles,hatfinite,reduced_poles)]
    assert sums[0]==sums[2],sums
    ordered={
        tuple(map(tuple,np.vstack((np.zeros(4,dtype=int),np.cumsum(settings(5)[0][list(perm)],axis=0))).tolist())): perm
        for perm in permutations(range(5))}
    assert len(ordered)==120
    print("UV sums matched",str(sums),flush=True)
    checks=[]
    exceptions=[]
    for rt,perm in sorted(ordered.items()):
        try:
            linearize(rt)
        except ValueError:
            assert rt not in raw and rt not in full
            exceptions.append(perm)
    assert len(exceptions)==2
    if a.wick:
        target=min(r for r in raw if poles[r])
        obs,n=wick_one(ordered[target])
        assert obs=={target:raw[target]}
        checks.append([ordered[target],n,len(raw[target])])
    payload={"barred_pole":str(sums[0]),"explicit_hat_finite":str(sums[1]),
             "pole_from_pinches":str(sums[2]),"raw_ordered_routes":len(raw),
             "routes_up_to_shift":len(cones),"pinched_pentagons":len(reduced),
             "constant_pinch_geometric_exceptions_zero_color":exceptions,
             "local_cubic_checks":P.validate_full_cubic(),"wick_checks":checks,
             "rows":[[ordered[r],r,pack(dict(raw[r])),str(poles[r]),str(hatfinite[r])] for r in sorted(raw)],
             "pinched_rows":[[r,pack(dict(reduced[r])),str(reduced_poles[r])] for r in sorted(reduced)]}
    a.dest.write_text(json.dumps(payload,separators=(",",":"))+"\n")
    print({k:v for k,v in payload.items() if not k.endswith("rows")},flush=True)

if __name__=="__main__":
    main()
