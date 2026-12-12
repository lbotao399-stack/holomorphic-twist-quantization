#!/usr/bin/env python3
"""Explicit ordinary BMHV Ward ring sum with exterior gauge ghost and vector."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import product
from pathlib import Path
from math import prod
import json
import sympy as S
import numpy as np
H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
W=load("check-bb-g2-ordinary-two-field-ward")
F=load("bmhv-routed-finite-masters")
L,M,B=W.L,W.M,W.B
def packets():
    ff=W.A.contract_source(M.product(M.f_part("A"),M.f_part("B"),"curvature_squared"))
    for seq in [(),(W.g3,),(W.g4,),(W.g3,W.g3)]:
        yield "vector",ff,seq,[("V",0,"C"),("V",1,"D")]
    gh=M.ghost_gluon()
    afd=L.v_dd_vertex()
    yield "antighost",ff,(gh,gh),[("c",0,"C"),("cb",1,"D")]
    for seq in [(gh,afd),(afd,gh)]:
        yield "vector-antifield",ff,seq,[("c",0,"C"),("Vd",1,"D")]

def raw():
    routes=defaultdict(lambda:defaultdict(dict))
    local=defaultdict(lambda:[S.Integer(0),S.Integer(0)])
    n=defaultdict(int)
    for name,src,seq,ext in packets():
        r=W.N.Check(ext)
        r.run(src,seq,ext,order=2)
        for rt,pp in r.data.items():
            for i,z in pp.items():
                vals=routes[name][rt]
                vals[i]=vals.get(i,0)+z
        r=W.A.Ring(ext,3)
        r.run(src,seq,ext,order=2)
        n[name]+=r.visited
        for pp in L.store_to_polys(r.store,ext).values():
            for k,nums in pp.items():
                for j,label in enumerate(("pole","fin")):
                    local[name][j]+=r.weights[L.ck_load(k)]*S.sympify(nums[label])
    anti,gh=routes["vector-antifield"],routes["antighost"]
    for rt in anti.keys() | gh.keys():
        predicted={}
        for (k,e),a in anti.get(rt,{}).items():
            if not np.any(a):continue
            for mu in range(4):
                ee=list(e)
                ee[4+mu]+=1
                ix=k,tuple(ee)
                predicted[ix]=predicted.get(ix,0)+1j*a[mu]
        observed=gh.get(rt,{})
        assert all(np.array_equal(np.asarray(predicted.get(ix,0)),np.asarray(observed.get(ix,0)))
                   for ix in predicted.keys() | observed.keys()),rt
    print("Exact antighost/vector-antifield partner numerator identity",flush=True)
    return routes,local,n

def sew(raw,local,p,q,V):
    pols={"vector":(tuple(S.I*a for a in p),V),"vector-antifield":(V,),"antighost":()}
    phase={"vector":1,"vector-antifield":-sum(a*a for a in q),"antighost":-S.I*sum(a*z for a,z in zip(q,V))}
    subs={}
    for k,m in enumerate((p,q)):
        subs.update(zip(L.LEGS[k]["p"],[sum(L.num(a)*z for a,z in zip(r,m)) for r in L.A4]))
    subs0=dict(subs)
    x=S.symbols("x:4")
    ans={}
    for name,paths in raw.items():
        subs=dict(subs0)
        if name=="vector":
            for j in range(2):
                subs.update(zip(L.LEGS[j]["V"],[sum(L.num(a)*z for a,z in zip(r,pols[name][j])) for r in L.A4]))
        else:
            subs[L.LEGS[0]["c"]]=1
            if name=="vector-antifield":
                subs.update(zip(L.LEGS[1]["Vd"],[sum(L.num(a)*z for a,z in zip(r,V)) for r in L.A4]))
            else:
                subs[L.LEGS[1]["cb"]]=1
        rows=defaultdict(lambda:0)
        for rt,poly in paths.items():
            shift=tuple(sum(a*z for a,z in zip(rt[0],k)) for k in zip(p,q))
            rout=tuple(tuple(a-b for a,b in zip(j,rt[0])) for j in rt)
            for (k,e),a in poly.items():
                if not np.any(a):continue
                val=sum(L.num(a[ix])*prod(t[j] for j,t in zip(ix,pols[name])) for ix in np.ndindex(a.shape) if a[ix])
                if val:rows[rout]+=val*prod(t**j for t,j in zip(p+q,e))*prod((a-b)**j for a,b,j in zip(x,shift,k))
        ans[name]=({rt:z for rt,v in rows.items() if (z:=S.expand(phase[name]*v))},
                   *(S.expand(phase[name]*z.xreplace(subs)) for z in local[name]))
    return ans

def numeric(raw,local):
    ledger=[]
    for p,q,V in [((1,0,2,0),(0,1,0,1),(1,1,0,1)),((2,0,1,-1),(1,2,-1,0),(1,0,1,1)),((2,0,1,-1),(1,2,-1,1),(1,0,1,1))]:
        verified={}
        units=S.symbols("x:4")
        for name,(rs,lp,hat) in sew(raw,local,p,q,V).items():
            pole=finite=0
            for rt,z in rs.items():
                paths=tuple(tuple(a*u+b*v for u,v in zip(p,q)) for a,b in rt)
                pp,ff=F.reduce(paths,S.Poly(z,*units).terms())
                pole+=pp; finite+=ff
            p0,ff,hh=map(S.expand,(pole,finite,hat))
            assert p0==lp,(name,p0,lp)
            verified[name]=[p0,ff,hh]
        total=[S.expand(sum(z[j] for z in verified.values())) for j in range(3)]
        print(p,q,V,verified,total,flush=True)
        assert total[0]==0 and S.expand(sum(total[1:]))==0,(p,q,V,verified,total)
        ledger.append({"ghost_momentum":p,"vector_momentum":q,"vector_polarization":V,
                       "ordinary_amplitudes":{n:list(map(str,a)) for n,a in verified.items()},
                       "total":[str(total[0]),str(S.expand(sum(total[1:])))]})
    return ledger

def general(raw,local):
    from functools import lru_cache
    from sympy.polys.rings import ring
    A=load("check-bb-g2-minus-antifield-angular")
    u,v,b,c=A.u,A.v,A.b,A.c
    p,q=S.symbols("p:4"),S.symbols("q:4")
    A.W.Q.variables=S.symbols("x:4")+p+q
    sub=dict(zip(p+q,u+tuple(b*z+c*w for z,w in zip(u,v))))
    scalar=S.QQ.frac_field(b,c)
    cm,*_=ring((b,c),S.QQ_I)
    frame,*_=ring(u+v+(b,c),S.QQ_I,order="grevlex")
    rules=[sum(z*z for z in u)-1,sum(z*z for z in v)-1,sum(z*w for z,w in zip(u,v))]
    gb=[frame.from_expr(z) for z in S.groebner(rules,*u,*v,b,c,order="grevlex",domain=S.QQ_I)]
    @lru_cache(None)
    def reduced(co):
        out=defaultdict(lambda:cm.zero)
        for ex,a in frame.from_expr(S.expand(co)).rem(gb).items():
            out[ex[:8]]+=cm.term_new(ex[8:],a)
        return out
    @lru_cache(None)
    def integral(rt,ex):
        return tuple(scalar.from_sympy(y) for y in A.integral(rt,ex))
    rows=[]
    for mu in range(4):
        ps=sew(raw,local,p,q,tuple(int(i==mu) for i in range(4)))
        pole=S.expand(sum(t[1] for t in ps.values()))
        assert not pole,(mu,pole)
        hat=S.expand(sum(t[2] for t in ps.values()))
        routes=defaultdict(lambda:0)
        for r,_,_ in ps.values():
            for rt,z in r.items():routes[rt]+=z
        terms=[]
        denom=scalar.field.ring.one
        for rt,z in sorted(routes.items()):
            zz=A.project(S.expand(z))
            if not zz:continue
            r=sorted(set(rt))
            scales=sorted([S.expand((a0-a1+b*(b0-b1))**2+c*c*(b0-b1)**2)
                           for i,(a0,b0) in enumerate(r) for a1,b1 in r[i+1:]],key=str)
            assert all(t in A.scales for t in scales) and (len(r)!=3 or scales==sorted(A.scales,key=str)),(rt,scales)
            print("symbolic",mu,rt,len(zz),flush=True)
            for ex,a in zz.items():
                val=integral(rt,ex)
                for t in val:
                    if t:denom=denom.lcm(t.denom)
                terms.append((a,val))
        summed=defaultdict(lambda:cm.zero)
        for a,vals in terms:
            scaled=[(j,cm.from_dict(t.numer*denom.exquo(t.denom),orig_domain=S.QQ))
                    for j,t in enumerate(vals) if t]
            for i,z in reduced(a.as_expr()).items():
                for j,t in scaled:
                    summed[j,i]+=z*t
        fac=cm.from_dict(denom,orig_domain=S.QQ)
        for i,z in reduced(hat.xreplace(sub)).items():
            summed[1,i]+=z*fac
        assert not any(summed.values()),(mu,[(k,z.as_expr()) for k,z in summed.items() if z])
        print("Exact symbolic zero remainder",mu,flush=True)
        rows.append({"vector_component":mu,"hat_finite":str(hat),"remainders":["0"]*6})
    return rows

if __name__=="__main__":
    r,l,c=raw()
    o=numeric(r,l)
    import sys
    exact=general(r,l) if "--general" in sys.argv else None
    (H/"out/bb-g2-ordinary-pure-gauge-ward.json").write_text(json.dumps({"local_attachments":c,"comparisons":o,"general_momentum_comparison":exact},indent=2)+"\n")
