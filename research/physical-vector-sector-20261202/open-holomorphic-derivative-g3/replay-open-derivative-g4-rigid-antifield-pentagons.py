#!/usr/bin/env python3
"""Open relative-source pentagons with one ordinary rigid gaugino antifield vertex."""
import argparse,json
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import permutations,product
from pathlib import Path
from math import prod
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/f"{n}.py")).load_module()
C=load("check-open-derivative-g4-ordinary-vector-pentagon-masters")
R=C.R; B=R.B
U=R.W.X.U
O=load("ordered-bb-vector-cycle")
Z=(0,)*4

def euler(mom,lam):
    M=R.W.M
    return np.einsum("m,mab->ab",mom[0],np.array([M.C4@t for t in M.GAM]))@(1j*lam)

def raw_spin(order,spin,hat=False):
    import run_ff_derivative as D
    mom,pol,colors=R.settings(order)
    _,physical,_=R.R.settings(4)
    if order==3:physical=tuple(map(np.array,R.W.G.POL))
    factor=euler(mom,physical[0])[spin]
    A,Bb,*ext=colors
    source=O.M.f_part()[0].tensor
    deriv=np.array([1j*s[0,0] for s in D.MD.SIG])
    rigid=U.jrigid(spin).terms[0].tensor
    # The two vector sockets are interchangeable: the color sign
    # compensates the antisymmetry of the rigid Lorentz tensor.
    dim=5 if hat else 4
    zero=(0,)*dim
    E=tuple(tuple(int(j==i) for j in range(dim)) for i in range(dim))
    pad=int(hat)
    rigid=np.pad(rigid-rigid.T,((0,pad),(0,pad)))
    source=np.pad(source,((0,pad),(0,0)))
    def vertex(P,m,V):
        base={(*k,*((0,) if hat else ())):np.pad(v,((0,pad),(0,pad)))
              for k,v in O.vertex(P,m,V).items()}
        if hat:
            # Mixed transitions follow the two surviving metric pairings.
            terms=defaultdict(lambda:np.zeros((5,5),complex))
            slopes=(1,-1,0)
            shifts=(np.pad(P,(0,1)),-np.pad(P+m,(0,1)),np.pad(m,(0,1)))
            for i,j in product(range(5),repeat=2):
                if i<4 and j<4:continue
                for k in range(4):
                    mu=(i,j,k)
                    for a,b,c in permutations(range(3)):
                        if mu[a]!=mu[c]:continue
                        w=-1j*((b-a)*(c-a)*(c-b)//2)*V[k]
                        terms[zero][i,j]+=w*shifts[a][mu[b]]
                        terms[E[mu[b]]][i,j]+=w*slopes[a]
            for k,v in terms.items():base[k]=base.get(k,0)+v
        return base
    ans={}
    for perm in permutations(range(order)):
        def color(a,b):
            return sum(prod(O.C.structure(u[j],u[j+1],ext[perm[j]]) for j in range(order))
                for mid in product((1,2,3),repeat=order-1) for u in [(a,*mid,b)])
        weight=factor*(color(A,Bb)-color(Bb,A))/2
        if not weight:continue
        p=np.zeros(4,dtype=int); routes=[Z]
        chain={E[j]:-source[:,j] for j in range(4)}
        for j in perm:
            chain=O.matprod(chain,{zero:rigid} if j==0 else vertex(p,mom[j],pol[j]))
            p+=mom[j]
            routes.append(tuple(map(int,p)))
        right={E[j]:source[:,j] for j in range(4)}
        right[zero]=source@p
        polyn=O.matprod(chain,right)
        out=defaultdict(complex)
        for k,z in polyn.items():
            out[k]-=z*weight*(deriv@p)
            for i in range(4):out[O.join(k,E[i])]-=2*z*weight*deriv[i]
        vals=[(k,R.R.M.R.dyadic(z)) for k,z in sorted(out.items()) if z]
        if vals:ans[tuple(routes)]=vals
    return ans,R.R.M.R.dyadic(complex(factor))

class RigidWick(R.VectorRing):
    def __init__(self,mom,pol,s,colors,perm):
        super().__init__(mom,pol,colors,perm)
        self.ef=s

    def emit(self,ts,legs,ext,free):
        links=tuple(((i,legs[i][0 if i==0 else 1]),(i+1,legs[i+1][0]))
                    for i in range(len(legs)-1))+(((len(legs)-1,legs[-1][1]),(0,legs[0][1])),)
        p=self.chosen
        assert p is not None
        assign=dict(zip(free,p))
        if any((ts[i].slots[j].f=="D")!=(e==0) for (i,j),e in assign.items()):return
        cols=self.color_key(tuple(ts),links,tuple(assign.items()),ext)
        if cols is None:return
        weight=self.ef*R.R.col(cols[1],self.ct)
        if not weight:return
        self.counts+=1
        rr=[Z,*map(tuple,np.cumsum(self.mom[list(p)],axis=0).tolist())]
        packed=tuple(self.packed(t,tuple(sorted((j,k) for (v,j),k in assign.items() if v==i and k)))
                         for i,t in enumerate(ts))
        ee=tuple(("X" if j else "D",j,k) for _,j,k in ext)
        out=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,packed,legs,links,assign,ee,out)
        for (n,k,h),v in out.get(cols[1],{}).items():
            assert n==len(rr) and not h
            self.rows[tuple(rr)][k]+=weight*v.get(0,0)

def raw_wick(order,spin,perm):
    mom,pol,c=R.settings(order)
    phys=R.R.settings(4)[1] if order==4 else tuple(map(np.array,R.W.G.POL))
    sg=euler(mom,phys[0])[spin]
    ring=RigidWick(mom,pol,sg,c,perm)
    vv=R.W.G.P.F.barred(R.W.G.P.F.R.R.g3)
    v=[t for t in vv.terms if not any(s.hat for s in t.slots)]
    rigid=U.jrigid(spin).terms
    ext=tuple(("D" if not j else "V",j,"CDEF"[j]) for j in range(order))
    k=perm.index(0)
    walk=lambda term: [(a,b,tuple(i for i in range(len(term.slots)) if i not in (a,b)))
         for a,b in permutations(range(len(term.slots)),2) if term.slots[a].f==term.slots[b].f=="V"]
    for s in R.W.G.P.F.relative_sources(False)["partial"].terms:
        if s.order or len(s.slots)!=2 or any(t.hat for t in s.slots):continue
        for ts in product([s],*[rigid if j==k else v for j in range(order)]):
            for row in product(*map(walk,ts)):
                legs=tuple((a,b) for a,b,_ in row)
                fr=tuple((i,j) for i,(_,_,rr) in enumerate(row) for j in rr)
                ring.emit(ts,legs,ext,fr)
    data={r:[(k,R.R.M.R.dyadic(complex(v))) for k,v in sorted(d.items()) if v] for r,d in ring.rows.items()}
    ring.color_key.cache_clear()
    return {r:v for r,v in data.items() if v},ring.counts

def verify_wick(job):
    order,spin,p,r,num=job
    calc,n=raw_wick(order,spin,p)
    assert calc=={r:num},(order,spin,p,next((k,calc.get(k),{r:num}.get(k)) for k in calc.keys()|{r} if calc.get(k)!={r:num}.get(k)))
    return list(p),n,len(num)

def main():
    a=argparse.ArgumentParser()
    a.add_argument("order",type=int,choices=(3,4))
    a.add_argument("dest",type=Path)
    a.add_argument("--wick",action="store_true")
    b=a.parse_args()
    out={}
    for j in (0,1):
        raw,ef=raw_spin(b.order,j)
        hats,_=raw_spin(b.order,j,hat=True)
        barred={r:[(k[:-1],z) for k,z in v if k[-1]==0] for r,v in hats.items()}
        assert {r:v for r,v in barred.items() if v}==raw
        for r,n in raw.items():assert C.reflected_numerator(n,r[-1])==raw[C.reflected(r)]
        info={"euler_factor":str(ef),"raw_routes":len(raw),"raw_coefficients":sum(map(len,raw.values()))}
        if b.order==4:
            info.update({"barred_pole":R.ordinary_poles(raw),"explicit_hat_finite":R.hat_finite(hats)})
        else:
            info["boxes"]=R.masters(raw)
        if b.wick and raw:
            route=next(iter(raw))
            mom,_,_=R.settings(b.order)
            chosen=next(p for p in permutations(range(b.order)) if tuple(map(tuple,np.vstack((np.zeros(4,dtype=int),np.cumsum(mom[list(p)],axis=0))).tolist()))==route)
            info["direct_wick_control"]=verify_wick((b.order,j,chosen,route,raw[route]))
        out[str(j)]=info
        print(j,ef,len(raw),info["barred_pole"]["total"] if b.order==4 else info["boxes"],info.get("explicit_hat_finite",{}).get("total"),flush=True)
    b.dest.write_text(json.dumps(out,indent=2)+"\n")

if __name__=="__main__":
    main()
