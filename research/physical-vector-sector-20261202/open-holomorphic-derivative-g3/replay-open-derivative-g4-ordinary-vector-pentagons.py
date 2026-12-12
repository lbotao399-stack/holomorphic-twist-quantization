#!/usr/bin/env python3
"""Direct barred ordinary incoming vector pentagons for the literal relative source."""
from collections import defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import permutations,product
from math import comb,prod,factorial
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/f"{n}.py")).load_module()
R=load("replay-open-derivative-g4-complete-marked")
W=load("check-open-derivative-g3-complete-box-cuts")
F=load("bmhv-five-route-master-probe")
B=R.B

class VectorRing(R.Fast):
    def __init__(self,mom,pol,colors,chosen=None):
        super().__init__(R.M.R.Numerator(mom),pol,colors)
        self.rows=defaultdict(lambda:defaultdict(complex))
        self.chosen=chosen

    def emit(self,ts,legs,ext,free):
        links=tuple(((i,legs[i][0 if i==0 else 1]),(i+1,legs[i+1][0]))
                    for i in range(len(legs)-1))+(((len(legs)-1,legs[-1][1]),(0,legs[0][1])),)
        for p in ([self.chosen] if self.chosen is not None else permutations(range(len(ext)))):
            assign=dict(zip(free,p))
            cols=self.color_key(tuple(ts),links,tuple(assign.items()),ext)
            if cols is None:continue
            weight=R.col(cols[1],self.ct)
            if not weight:continue
            self.counts+=1
            route=np.zeros((len(ts),4),dtype=int)
            for (i,_),e in assign.items():
                if i:route[i:]+=self.mom[e]
            rt=tuple(map(tuple,route.tolist()))
            assert len(set(rt))==len(ts)
            # Unlike the marked runner, compress every exterior axis, including axis 0.
            packed=tuple(self.packed(t,tuple(sorted((j,k) for (v,j),k in assign.items() if v==i)))
                         for i,t in enumerate(ts))
            ee=tuple(("X",j,k) for _,j,k in ext)
            out=defaultdict(lambda:defaultdict(dict))
            B.Ring.evaluate(self,packed,legs,links,assign,ee,out)
            for (n,k,h),v in out.get(cols[1],{}).items():
                assert n==len(rt) and not h
                self.rows[rt][k]+=weight*v.get(0,0)

def slots(t):
    assert all(s.f=="V" and not s.hat for s in t.slots)
    return [(a,b,tuple(j for j in range(len(t.slots)) if j not in (a,b)))
            for a,b in permutations(range(len(t.slots)),2)]

def settings(order):
    mom,pol,c=R.settings(4)
    if order==3:
        mom=np.array(W.G.MOM)
        pol=tuple(map(np.array,W.G.POL))
        c=W.G.COLOR
    spatial=tuple(pol)
    sew=W.M.QV_bar_spinor()@spatial[0]
    pol=(sew,*spatial[1:])
    c=c[:order+2]
    return mom,pol,c

def assemble(order,plain=False,chosen=None):
    mom,pol,c=settings(order)
    ext=tuple(("V",j,"CDEF"[j]) for j in range(order))
    srcs=W.G.P.F.relative_sources(False)
    if plain:
        srcs={"plain":W.M.product(W.M.f_part("A"),W.M.f_part("B"),"plain-control")}
    vv=W.G.P.F.barred(W.G.P.F.R.R.g3)
    v=B.Vertex(vv.name,[t for t in vv.terms if not any(s.hat for s in t.slots)],vv.order)
    assert v.terms
    ring=VectorRing(mom,pol,c,chosen)
    for src in srcs.values():
        for t in src.terms:
            if t.order or len(t.slots)!=2 or any(s.hat for s in t.slots):continue
            for ts in product(*[[t],*[v.terms for _ in range(order)]]):
                for row in product(*[slots(z) for z in ts]):
                    legs=tuple((a,b) for a,b,_ in row)
                    free=tuple((i,j) for i,(_,_,ks) in enumerate(row) for j in ks)
                    ring.emit(ts,legs,ext,free)
    ring.color_key.cache_clear()
    ans={}
    for route,items in sorted(ring.rows.items()):
        nz=[(k,R.M.R.dyadic(complex(z))) for k,z in sorted(items.items()) if z]
        if nz:ans[route]=nz
    return ans,ring.counts

def matrix_chain(order,hat=False):
    import run_ff_derivative as D
    O=load("ordered-bb-vector-cycle")
    mom,pol,colors=settings(order)
    A,Bb,*ex=colors
    color_names=(1,2,3)
    source=O.M.f_part()[0].tensor
    deriv=np.array([1j*s[0,0] for s in D.MD.SIG])
    Z,E=O.Z,O.E
    if hat:
        source=np.pad(source,((0,1),(0,1)))
        deriv=np.pad(deriv,(0,1))
        Z=(0,)*5
        E=tuple(tuple(int(i==j) for i in range(5)) for j in range(5))

    def vertex(P,m,V):
        if not hat:return O.vertex(P,m,V)
        const=(np.pad(P,(0,1)),-np.pad(P+m,(0,1)),np.pad(m,(0,1)))
        slope=(1,-1,0)
        data={k:np.zeros((5,5),complex) for k in (Z,*E)}
        for i,j,k in product(range(5),range(5),range(4)):
            if V[k]==0:continue
            mu=(i,j,k)
            for a,b,c in permutations(range(3)):
                if mu[a]!=mu[c]:continue
                phase=-1j*((b-a)*(c-a)*(c-b)//2)
                data[Z][i,j]+=phase*const[a][mu[b]]*V[k]
                data[E[mu[b]]][i,j]+=phase*slope[a]*V[k]
        return {k:v for k,v in data.items() if np.any(v)}
    ans={}
    for perm in permutations(range(order)):
        def weight(a,b):
            return sum(prod(O.C.structure(u[j],u[j+1],ex[perm[j]]) for j in range(order))
                       for mids in product(color_names,repeat=order-1) for u in [(a,*mids,b)])
        color=(weight(A,Bb)-weight(Bb,A))/2
        if not color:continue
        p=np.zeros(4,dtype=int)
        routes=[O.Z]
        left={E[j]:-source[:,j] for j in range(4)}
        for j in perm:
            left=O.matprod(left,vertex(p,mom[j],pol[j]))
            p+=mom[j]
            routes.append(tuple(map(int,p)))
        right={E[j]:source[:,j] for j in range(4)}
        right[Z]=source[:,:4]@p
        base=O.matprod(left,right)
        val=defaultdict(complex)
        for k,v in base.items():
            val[k]-=color*(deriv[:4]@p)*v
            for j in range(4):
                kk=O.join(k,E[j])
                val[kk]-=2*color*deriv[j]*v
        obs=[(k,R.M.R.dyadic(z)) for k,z in sorted(val.items()) if z]
        if obs:ans[tuple(routes)]=obs
    return ans

def shift_poly(row,origin):
    out=defaultdict(lambda:S.S.Zero)
    for k,z in row:
        for j in product(*(range(t+1) if p else (t,) for t,p in zip(k,origin))):
            out[j]+=z*prod(comb(a,b)*(-p)**(a-b) for a,b,p in zip(k,j,origin))
    return tuple((j,str(x)) for j,x in sorted(out.items()) if x)

@lru_cache(None)
def angular(k):
    if any(v%2 for v in k):return S.S.Zero
    return S.Rational(prod(B.dfact(v-1) for v in k),prod(range(4,4+sum(k),2)))

def increment(k,i):
    return tuple(x+(j==i) for j,x in enumerate(k))

def ordinary_poles(raw):
    a,b={},{}
    for routes,num in raw.items():
        n=len(routes)
        assert n==5
        rank=2*n-4
        p=[sum(x)/S.Integer(n) for x in zip(*routes)]
        x,y=S.S.Zero,S.S.Zero
        for k,z in num:
            j=sum(k)
            assert j<=rank+1
            if j==rank:
                x+=z*angular(k)
                y+=z*angular(k)
            elif j==rank+1:
                # Cartesian denominator Taylor term and denominator-first
                # numerator shift by the exact simplex centroid.
                x-=2*n*z*sum(q*angular(increment(k,i)) for i,q in enumerate(p))
                y-=z*sum(q*v*angular(tuple(x-(i==j) for i,x in enumerate(k)))
                         for j,(q,v) in enumerate(zip(p,k)) if v)
        assert S.expand(x-y)==0,(routes,x,y)
        a[routes]=str(S.expand(x))
    return {"per_route":[[r,p] for r,p in sorted(a.items())],
            "total":str(S.expand(sum(S.sympify(p) for p in a.values())))}

@lru_cache(None)
def hat_angular(k):
    if any(v%2 for v in k):return S.S.Zero
    h=k[-1]//2
    assert h>0
    return -factorial(h-1)*prod(S.rf(S.Rational(1,2),v//2) for v in k[:-1])/S.rf(2,sum(k)//2)

def hat_finite(raw):
    out={}
    for routes,num in raw.items():
        assert len(routes)==5
        rank=2*len(routes)-4
        p=[sum(x)/S.Integer(len(routes)) for x in zip(*routes)]
        x=y=S.S.Zero
        for k,z in num:
            assert not k[-1]%2
            if k[-1]==0:continue
            j=sum(k)
            assert j<=rank+1
            if j==rank:
                x+=z*hat_angular(k);y+=z*hat_angular(k)
            elif j==rank+1:
                x-=2*len(routes)*z*sum(q*hat_angular(increment(k,i)) for i,q in enumerate(p))
                y-=z*sum(q*v*hat_angular(tuple(x-(i==j) for i,x in enumerate(k)))
                         for j,(q,v) in enumerate(zip(p,k[:4])) if v)
        assert S.expand(x-y)==0,(routes,x,y)
        out[routes]=str(S.expand(x))
    return {"per_route":[[r,p] for r,p in sorted(out.items())],
            "total":str(S.expand(sum(S.sympify(p) for p in out.values())))}

def validate_full_cubic():
    # Independently sum the unsymmetrized BMHV action terms at each
    # of the 100 local index choices and arbitrary shifted momenta.
    all_terms=W.G.P.F.R.R.g3.terms
    checks=0
    for shift in ((0,0,0,0),(1,-2,4,1)):
        p=np.asarray((2,1,-1,3,5))
        q=np.asarray((0,-1,3,2,0))
        p=p+np.asarray((*shift,0))
        ps=(p,-p-q,q)
        for mu in product(range(5),range(5),range(4)):
            seen=0j
            want=0j
            for a,b,c in permutations(range(3)):
                ix=tuple(mu[k] for k in (a,b,c))
                sign=(b-a)*(c-a)*(c-b)//2
                if ix[0]==ix[2]:want+=-1j*sign*ps[a][ix[1]]
                for t in all_terms:
                    if [x==4 for x in ix]!=[z.hat for z in t.slots]:continue
                    bar=tuple(x for x in ix if x<4)
                    if t.mom_slots:
                        for j in range(4):seen+=sign*t.tensor[bar+(j,)]*ps[(a,b,c)[t.mom_slots[0]]][j]
                    else:
                        i,_=t.hat_mom[0]
                        seen+=sign*t.tensor[bar]*ps[(a,b,c)[i]][4]
            assert seen==want,(shift,mu,seen,want)
            checks+=1
    return checks

def get_hats(order,barred):
    full=matrix_chain(order,hat=True)
    check={p:[(k[:-1],v) for k,v in row if k[-1]==0] for p,row in full.items()}
    assert {p:row for p,row in check.items() if row}==barred
    return hat_finite(full)|{"local_cubic_checks":validate_full_cubic()}

def masters(raw,journal=None):
    cache={}
    if journal and journal.exists():
        cache=dict(json.loads(l) for l in journal.read_text().splitlines() if l)
    ans=defaultdict(lambda:S.S.Zero)
    for r,num in raw.items():
        if len(r)==5:
            w=F.affine_pinches(r)
            if not w:
                key=hashlib.sha256(repr((r,num)).encode()).hexdigest()
                by=cache.get(key)
                if by is None:
                    pole,finite=F.reduce(r,num)
                    assert S.expand(pole)==S.sympify(ordinary_poles({r:num})["total"])
                    by={str(z):str(finite.coeff(z)) for z in sorted(finite.free_symbols,key=str)
                        if z.name.startswith("box_") and finite.coeff(z)}
                    if journal:
                        with journal.open("a") as out:out.write(json.dumps([key,by])+"\n")
                    print("reduced",key,len(by),flush=True)
                for z,val in by.items():ans[z]+=S.sympify(val)
                continue
            pairs=[(r[:i]+r[i+1:],c) for i,c in enumerate(w)]
        else:pairs=[(r,S.S.One)]
        for p,c in pairs:
            origin=p[0]
            p0=tuple(tuple(x-y for x,y in zip(v,origin)) for v in p)
            top=W.X.cut(p0,shift_poly(num,origin))
            ans[str(F.scalar_symbol(p))]+=c*top
    return {z:str(S.expand(x)) for z,x in sorted(ans.items()) if x}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("order",type=int,choices=(3,4))
    p.add_argument("dest",type=Path)
    p.add_argument("--plain",action="store_true")
    p.add_argument("--raw-only",action="store_true")
    p.add_argument("--chain-only",action="store_true")
    p.add_argument("--pole-only",action="store_true")
    p.add_argument("--with-hats",action="store_true")
    p.add_argument("--external-order",type=int,nargs="+")
    p.add_argument("--journal",type=Path)
    a=p.parse_args()
    chosen=tuple(a.external_order) if a.external_order is not None else None
    def selected(raw):
        if chosen is None:return raw
        assert sorted(chosen)==list(range(a.order))
        mom,_,_=settings(a.order)
        route=tuple(map(tuple,np.vstack((np.zeros(4,dtype=int),np.cumsum(mom[list(chosen)],axis=0))).tolist()))
        return {route:raw[route]} if route in raw else {}
    r,n=(selected(matrix_chain(a.order)),None) if a.chain_only else assemble(a.order,a.plain,chosen)
    if not a.plain and not a.chain_only:
        reference=selected(matrix_chain(a.order))
        assert r==reference,[(k,r.get(k),reference.get(k)) for k in r.keys()|reference.keys() if r.get(k)!=reference.get(k)][:1]
    m={} if a.raw_only or a.pole_only else masters(r,a.journal)
    payload={"order":a.order,"color_surviving":n,"box_coefficients":m,
             "routed_numerators":[[q,[[k,str(x)] for k,x in row]] for q,row in sorted(r.items())]}
    if a.order==4:payload["barred_pole"]=ordinary_poles(r)
    if a.with_hats:
        assert chosen is None
        payload["explicit_hat_finite"]=get_hats(a.order,r)
    a.dest.write_text(json.dumps(payload,separators=(",",":"))+"\n")
    print({k:v for k,v in payload.items() if k!="routed_numerators"},len(r))

if __name__=="__main__":main()
