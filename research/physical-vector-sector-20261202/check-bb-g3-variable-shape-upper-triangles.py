#!/usr/bin/env python3
"""Reduce the two upper-only g^3 BMHV triangle channels on the variable shape."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
M=SourceFileLoader("variable_box",str(H/"check-bb-g3-variable-shape-boxes.py")).load_module()
U,F,B,z,pt=M.U,M.F,M.B,M.z,M.pt
R,W,T=z**2+6,z**2+10,z**2+2*z+19
targets={"q_r":(2,R,W),"p_plus_q_r":(7,R,T)}
canonical=lambda v:tuple(sorted(map(S.expand,v),key=S.default_sort_key))
target={canonical(val):name for name,val in targets.items()}

def triangle_tag(shifts):
    return target.get(canonical(F.sq(a,b) for a,b in combinations(shifts,2)))

def candidate(rt):
    shifts=tuple(tuple(k) for k in (S.Matrix(sorted(set(rt)))*pt).tolist())
    return [(name,facet) for facet in combinations(range(len(shifts)),3)
            if (name:=triangle_tag([shifts[i] for i in facet])) is not None]

class Raw(M.Raw):
    def evaluate(self,terms,legs,lines,assign,ext,results):
        rt=np.zeros((len(terms),3),dtype=int)
        for (v,_),j in assign.items():
            if v:rt[v:,ext[j][1]]+=1
        rt=tuple(sorted(tuple(map(int,x)) for x in rt))
        if not candidate_cached(rt):return
        key=self.colour(terms,lines,assign,ext)
        if key is None:return
        w=U.C.weights(key[1],3)[0]
        if not w:return
        data=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,terms,legs,lines,assign,ext,data)
        for (n,k,e),hs in data.get(key[1],{}).items():
            assert n==len(rt)
            if 0 not in hs:continue
            assert not any(e[1:])
            for arrays in product(*self.pol):
                value=hs[0]
                degree=e[0]
                for m,v in arrays:
                    degree+=m
                    value=np.tensordot(value,v,axes=(0,0))
                if value:
                    for m,x in self.sign:self.rows[rt][k,degree+m]+=w*value*x

candidate_cached=lru_cache(None)(candidate)

@lru_cache(None)
def forms(shifts):
    d=S.symbols("D:"+str(len(shifts)))
    origin=S.Matrix(shifts[0])
    Q=S.Matrix.hstack(*(S.Matrix(v)-origin for v in shifts[1:]))
    G=(Q.T*Q).applyfunc(S.expand)
    gram=S.factor(G.det())
    assert gram != 0
    adj=G.adjugate().applyfunc(S.expand)
    rhs=S.Matrix([(d[i+1]-d[0]-G[i,i])/2 for i in range(len(shifts)-1)])
    mu=(Q*adj*rhs).applyfunc(S.expand)
    trans=(gram*S.eye(4)-Q*adj*Q.T).applyfunc(S.expand)
    norm=S.expand(d[0]*gram**2-mu.dot(mu))
    return d,origin,gram,mu,trans,norm

def moment(terms,top,caps,linears,metrics,radial,dim,gram):
    # linears, metrics, radial are scaled by gram, gram, gram**2.
    # A polynomial term is discarded only if some denominator power
    # is exceeded and that route can no longer belong to this facet.
    zero=(0,)*len(top)
    def trunc(expr):
        return {m:a for m,a in S.Poly(expr,*top).terms() if a and all(x<=y for x,y in zip(m,caps))}
    def mult(a,b):
        out=defaultdict(lambda:S.S.Zero)
        for u,x in a.items():
            for v,y in b.items():
                w=tuple(i+j for i,j in zip(u,v))
                if all(i<=j for i,j in zip(w,caps)):out[w]+=x*y
        return {w:S.expand(c) for w,c in out.items() if c}
    base=tuple(trunc(x) for x in (*linears,radial))
    K=len(linears)
    @lru_cache(None)
    def power(i,n):
        if not n:return {zero:S.S.One}
        return mult(base[i],power(i,n-1))
    @lru_cache(None)
    def wick(indices):
        if not indices:return S.S.One
        i,*rest=indices
        return S.expand(sum(metrics[i,j]*wick(tuple(rest[:m]+rest[m+1:])) for m,j in enumerate(rest)))
    result=defaultdict(lambda:defaultdict(lambda:S.S.Zero))
    for k,a in terms.items():
        for ns in product(*(range(x+1) for x in k)):
            j=sum(ns)
            if j%2:continue
            ix=tuple(i for i,x in enumerate(ns) for _ in range(x))
            c=a*wick(ix)*prod(comb(u,v) for u,v in zip(k,ns))/prod(range(dim,dim+j,2))
            if c==0:continue
            v=power(K,j//2)
            for i,(u,w) in enumerate(zip(k,ns)):
                v=mult(v,power(i,u-w))
            for m,x in v.items():result[m][sum(k)+j//2]+=c*x
    return {m:sum(S.expand(a)/gram**j for j,a in by.items()) for m,by in result.items()}

@lru_cache(None)
def leftover(kept,missing,final_exponents,degree):
    # Average the residual positive power of the missing inverse
    # propagator in the remaining three-route loop.
    if not degree:return S.Integer(not any(final_exponents))
    d,origin,gram,mu,trans,norm=forms(kept)
    v=S.Matrix(missing)-origin
    lin=gram*(d[0]+v.dot(v))+2*mu.dot(v)
    metric=S.Matrix([[4*(v.T*trans*v)[0]]])
    return moment({(degree,):S.S.One},d,final_exponents,[lin],metric,norm,2,gram).get(final_exponents,S.S.Zero)

def facet_term(shifts,powers,facet,terms):
    d,origin,gram,mu,trans,norm=forms(shifts)
    lin=[S.expand(a-b*gram) for a,b in zip(mu,origin)]
    if len(shifts)==3:
        e=tuple(x-1 for x in powers)
        return S.cancel(moment(terms,d,e,lin,trans,norm,2,gram).get(e,S.S.Zero))
    dropped,=set(range(4))-set(facet)
    caps=tuple(x-1 if j!=dropped else max(map(sum,terms)) for j,x in enumerate(powers))
    a=moment(terms,d,caps,lin,trans,norm,1,gram)
    kept=tuple(shifts[i] for i in facet)
    return S.cancel(sum(v*leftover(kept,shifts[dropped],
                           tuple(powers[i]-m[i]-1 for i in facet),
                           m[dropped]-powers[dropped])
                        for m,v in a.items() if m[dropped]>=powers[dropped]))

def compute(name,ext,pol,tags,sign):
    buckets=defaultdict(lambda:defaultdict(complex))
    def barred(v):
        return B.Vertex(v.name,[t for t in v.terms if not any(x.hat for x in t.slots)
                                and not t.hat_mom and all(not c[2] for c in t.bilinears)],v.order)
    for _,src,seq in U.assignments(ext,tags,3,len(tags)==2):
        a=barred(src);b=tuple(map(barred,seq))
        if not a.terms or not all(v.terms for v in b):continue
        raw=Raw(ext,pol,sign)
        raw.run(a,b,ext,order=3)
        for rt,cols in raw.rows.items():
            for key,v in cols.items():buckets[rt][key]+=v
    output=defaultdict(lambda:S.S.Zero)
    for rt,vals in buckets.items():
        count=Counter(rt)
        rs=tuple(tuple(k) for k in (S.Matrix(list(count))*pt).tolist())
        powers=tuple(count.values())
        numer=defaultdict(lambda:S.S.Zero)
        for (k,e),a in vals.items():
            if a:numer[k]+=U.L.num(a)*z**e
        if not numer:continue
        for tag,facet in candidate_cached(rt):
            output[tag,len(rs)]+=facet_term(rs,powers,facet,numer)
    data={key:S.cancel(val) for key,val in output.items()}
    cache=H/"out"/"variable-shape-upper-triangle-shards"
    cache.mkdir(exist_ok=True)
    (cache/(name+".json")).write_text(json.dumps([[t,d,str(v)] for (t,d),v in data.items()])+"\n")
    print(name,"route-depths",len(data),flush=True)
    return name,data

def main():
    packets=list(M.packets())
    with ProcessPoolExecutor(3) as pool:
        packets=list(pool.map(run,packets))
    rec=json.loads((H/"out/bb-g3-ordinary-minus-antifield-polarization-basis-geometry0.json").read_text())
    row=next(x for x in rec["rows"] if x["gluino_spin"]==2 and x["vector_unit_component"]==1)
    totals=defaultdict(lambda:S.S.Zero)
    for name,out in packets:
        finite=S.sympify(row["full_groups"]["upper/"+name][1])
        for tag,scales in targets.items():
            key=S.Symbol("triangle_"+"_".join(map(str,sorted(S.sympify(u).subs(z,2) for u in scales))))
            direct=S.cancel(sum(v for (s,n),v in out.items() if s==tag))
            assert S.cancel(direct.subs(z,2)-finite.coeff(key))==0,(name,tag,direct,finite.coeff(key))
            totals[tag]+=direct
    totals={k:S.cancel(v) for k,v in totals.items()}
    result={"targets":{k:list(map(str,s)) for k,s in targets.items()},
            "fixed_z2_matches_per_packet":True,
            "sums":{k:str(v) for k,v in totals.items()},
            "packets":{n:{f"{s}_from_{d}_routes":str(v) for (s,d),v in out.items()} for n,out in packets}}
    (H/"out/bb-g3-variable-shape-upper-triangles.json").write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(totals,flush=True)
    assert all(v==0 for v in totals.values()),totals

def run(item):return compute(*item)

if __name__=="__main__":
    main()
