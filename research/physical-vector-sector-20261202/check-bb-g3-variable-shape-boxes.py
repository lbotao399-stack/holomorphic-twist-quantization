#!/usr/bin/env python3
"""Symbolic box coefficients of seven ordinary BMHV Ward packets."""
from collections import defaultdict, Counter
from itertools import product, permutations
from concurrent.futures import ProcessPoolExecutor, as_completed
from math import comb, prod
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name,str(H/(name+".py"))).load_module()
U=load("check-bb-g3-ordinary-minus-antifield-upper")
F=load("bmhv-routed-finite-masters")
B=U.B
z=S.Symbol("z", real=True)
pt=S.Matrix(((1,0,2,0),(0,1,0,1),(z,-1,1,2)))
pt0=np.array(pt.subs(z,0)).astype(int)

def label(routes):
    # Exact virtuality-polynomial graph, canonical under all vertex reorderings.
    refs=[tuple(S.expand(F.sq(t[a],t[b])) for a,b in ((0,1),(0,2),(0,3),(1,2),(1,3),(2,3)))
          for t in permutations(routes)]
    return min(refs,key=lambda t:tuple(S.default_sort_key(v) for v in t))

class Numerator(B.Engine):
    def momvec(self,mom,axis):
        k,c=mom
        finite=np.asarray(c)@pt0
        a={}
        for mu in range(4):
            unit=np.eye(4,dtype=complex)[mu]
            if k:
                kk=tuple(int(mu==j) for j in range(4))
                a[(0,kk,self.zero_e)]=unit*k
        if any(finite):
            a[(0,self.zero_k,self.zero_e)]=finite.astype(complex)
        if c[2]:
            a[(0,self.zero_k,(1,)+(0,)*11)]=np.array([c[2],0,0,0],complex)
        return B.PT([axis],a)
    def inv_sq(self,mom):
        return B.PT([], {(1,self.zero_k,self.zero_e):np.array(1.)})
    def uv(self,numerator,hat_rank):
        return {} if hat_rank else numerator.t

class Raw(U.Raw):
    def __init__(self,ext,pol,sign):
        super().__init__(ext,pt0,pol,sign)
        self.E=Numerator(3,12)
    def evaluate(self,terms,legs,lines,assign,ext,results):
        rt=np.zeros((len(terms),3),dtype=int)
        for (v,_),j in assign.items():
            if v:rt[v:,ext[j][1]]+=1
        rt=tuple(sorted(tuple(map(int,x)) for x in rt))
        if len(set(rt))!=4:return
        key=self.colour(terms,lines,assign,ext)
        if key is None:return
        w=U.C.weights(key[1],3)[0]
        if not w:return
        store=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,terms,legs,lines,assign,ext,store)
        for (n,k,e),hs in store.get(key[1],{}).items():
            assert n==len(rt)
            if 0 not in hs:continue
            assert not any(e[1:])
            for arrays in product(*self.pol):
                t=hs[0]
                degree=e[0]
                for m,v in arrays:
                    degree+=m
                    t=np.tensordot(t,v,axes=(0,0))
                if t:
                    for m,x in self.sign:
                        self.rows[rt][(k,degree+m)]+=w*t*x


@lru_cache(None)
def box_projection_data(shifts):
    d=S.symbols("D:4")
    origin=S.Matrix(shifts[0])
    Q=S.Matrix.hstack(*(S.Matrix(v)-origin for v in shifts[1:]))
    G=(Q.T*Q).applyfunc(S.expand)
    gram=S.factor(G.det())
    assert gram==8*z**2-8*z+47,gram
    adj=G.adjugate().applyfunc(S.expand)
    rhs=S.Matrix([(d[i+1]-d[0]-G[i,i])/2 for i in range(3)])
    mu=(Q*adj*rhs).applyfunc(S.expand)
    lin=[S.expand(x-y*gram) for x,y in zip(mu,origin)]
    T=(gram*S.eye(4)-Q*adj*Q.T).applyfunc(S.expand)
    norm=S.expand(d[0]*gram**2-mu.dot(mu))
    y=S.Matrix(4,4,lambda i,j:S.expand(F.sq(shifts[i],shifts[j])))
    return d,gram,lin,T,norm,y


def box_projection(shifts,powers,terms):
    d,gram,lin,T,norm,y=box_projection_data(shifts)
    mmax=tuple(q-1 for q in powers)
    needed=tuple(product(*(range(x+1) for x in mmax)))
    zero=(0,)*4
    def truncate(expr):
        by=S.Poly(expr,*d)
        return {m:c for m,c in by.terms() if all(a<=b for a,b in zip(m,mmax)) and c}
    def mult(a,b):
        ans=defaultdict(lambda:S.S.Zero)
        for u,x in a.items():
            for v,y in b.items():
                w=tuple(i+j for i,j in zip(u,v))
                if all(i<=j for i,j in zip(w,mmax)):ans[w]+=x*y
        return {w:S.expand(c) for w,c in ans.items() if c!=0}
    lp=tuple(truncate(x) for x in lin)
    npol=truncate(norm)
    @lru_cache(None)
    def powpoly(i,n):
        if not n:return {zero:S.S.One}
        return mult(lp[i] if i<4 else npol,powpoly(i,n-1))
    @lru_cache(None)
    def wick(indices):
        if not indices:return S.S.One
        i,*rest=indices
        return S.expand(sum(T[i,h]*wick(tuple(rest[:m]+rest[m+1:])) for m,h in enumerate(rest)))
    # The transverse projector carries one Gram denominator per pair;
    # the radial squared norm carries two and the parallel mean one.
    totals=defaultdict(lambda:defaultdict(lambda:S.S.Zero))
    for k,a in terms.items():
        for n in product(*(range(x+1) for x in k)):
            j=sum(n)
            if j%2:continue
            ix=tuple(i for i,r in enumerate(n) for _ in range(r))
            g=a*wick(ix)*prod(comb(u,v) for u,v in zip(k,n))/prod(range(1,j,2))
            if not g:continue
            poly=powpoly(4,j//2)
            for i,(u,v) in enumerate(zip(k,n)):poly=mult(poly,powpoly(i,u-v))
            for m,c in poly.items():totals[m][sum(k)+j//2]+=g*c
    @lru_cache(None)
    def master_coeff(r):
        if min(r)==0:return S.S.Zero
        if max(r)==1:return S.S.One
        i=next(i for i,x in enumerate(r) if x>1)
        w=tuple(a-int(j==i) for j,a in enumerate(r))
        inv=y.inv()
        b=master_coeff(w)
        pieces=[]
        for j,a in enumerate(w):
            x=(sum(w)+a-4)*b
            for k,p in enumerate(w):
                if k!=j and a>1:
                    v=tuple(q+int(m==k)-int(m==j) for m,q in enumerate(w))
                    x+=p*master_coeff(v)
            pieces.append(inv[i,j]*x)
        return S.cancel(sum(pieces)/w[i])
    return S.cancel(sum(master_coeff(tuple(q-j for q,j in zip(powers,m)))*
        sum(S.expand(c)/gram**e for e,c in totals[m].items()) for m in needed))


def compute(name,ext,pol,tags,sign):
    bags=defaultdict(lambda:defaultdict(complex))
    for _,src,seq in U.assignments(ext,tags,3,len(tags)==2):
        barred=lambda v:B.Vertex(v.name,[t for t in v.terms if not any(x.hat for x in t.slots)
                                         and not t.hat_mom and all(not c[2] for c in t.bilinears)],v.order)
        sv=barred(src);vs=tuple(map(barred,seq))
        if not sv.terms or not all(x.terms for x in vs):continue
        r=Raw(ext,pol,sign);r.run(sv,vs,ext,order=3)
        for rt,nums in r.rows.items():
            for ke,a in nums.items():bags[rt][ke]+=a
    out={}
    for rt,nums in bags.items():
        if not any(nums.values()):continue
        counts=Counter(rt)
        assert len(counts)==4
        shifts=tuple(tuple(k) for k in (S.Matrix(list(counts))*pt).tolist())
        powers=tuple(counts.values())
        terms=defaultdict(lambda:S.S.Zero)
        for (k,e),a in nums.items():
            if a:terms[k]+=U.L.num(a)*z**e
        coeff=box_projection(shifts,powers,terms)
        key=label(shifts)
        out[key]=S.cancel(out.get(key,S.S.Zero)+coeff)
    return {k:v for k,v in out.items() if v}

def packets():
    U.geometry=lambda _: (tuple(map(tuple,pt0)),(0,1,0,0))
    # Each exterior factor is constant except the fermion curvature
    # polarization (linear), the antighost Ward sign (linear), and
    # the vector antifield Euler sign (quadratic). The derivative
    # coefficients below come directly from the pinned tree rules.
    v=np.array([0,1,0,0])
    varied=np.array([1,0,0,0])
    for name,ext,_,pol,tags,s in U.cases(2):
        P=[[(0,a)] for a in pol]
        sg=[(0,s)]
        if name=="vary_gluino_to_vector":
            d=np.zeros(4,complex)
            for j in (0,1):d[j]=-2j*varied@U.J(j).terms[0].tensor@v
            P[1].append((1,d))
        if name=="vary_antighost_to_vector":
            sg.append((1,-1j*(varied@v)))
        if name=="vary_vector_antifield_to_vector":
            sg.extend(((1,-2*(pt0[2]@varied)),(2,-1)))
        for x in (-1,2,3):
            base=np.array(pt.subs(z,x)).astype(int)
            U.geometry=lambda _:(tuple(map(tuple,base)),(0,1,0,0))
            fixed=next(r for r in U.cases(2) if r[0]==name)
            assert complex(sum(x**e*a for e,a in sg))==fixed[-1]
            assert all(np.array_equal(sum(x**e*a for e,a in q),v) for q,v in zip(P,fixed[3]))
        U.geometry=lambda _: (tuple(map(tuple,pt0)),(0,1,0,0))
        yield name,ext,P,tags,sg

def at_point(pol,n):
    edges=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
    Y={ij:v.subs(z,n) for ij,v in zip(edges,pol)}
    return min(tuple(Y[tuple(sorted((t[i],t[j])))] for i,j in edges)
               for t in permutations(range(4)))

def main():
    fixed=json.loads((H/"out/bb-g3-ordinary-minus-antifield-polarization-basis-geometry0.json").read_text())
    row=next(a for a in fixed["rows"] if a["gluino_spin"]==2 and a["vector_unit_component"]==1)
    todo=list(packets())
    data={}
    total=defaultdict(lambda:S.S.Zero)
    with ProcessPoolExecutor(3) as pool:
        jobs={pool.submit(compute,*args):args[0] for args in todo}
        for job in as_completed(jobs):
            name=jobs[job]
            ans=job.result()
            check=S.sympify(row["full_groups"]["upper/"+name][1])
            observed=defaultdict(lambda:S.S.Zero)
            for pol,q in ans.items():
                labels=at_point(pol,2)
                observed[S.Symbol("box_"+"_".join(map(str,labels)))]+=S.cancel(q.subs(z,2))
                total[pol]+=q
            expected={a:check.coeff(a) for a in check.free_symbols if a.name.startswith("box_")}
            assert {a:S.cancel(b) for a,b in observed.items() if b}==expected,(name,observed,expected)
            data[name]=[[list(map(str,k)),str(v)] for k,v in sorted(ans.items(),key=lambda e:str(e[0]))]
            print(name,len(ans),flush=True)
    assert data["vary_vector_to_gluino"]
    remaining={k:S.cancel(v) for k,v in total.items()}
    assert all(not a for a in remaining.values()),remaining
    # The lower and bulk groups' maximal number of distinct routes is three;
    # this receipt addresses the seven upper source packets only.
    result={"z_parameter":"r_0","fixed_z2_agrees_per_packet":True,"all_upper_box_coefficients_cancel":True,
            "box_channels":[list(map(str,k)) for k in sorted(total,key=str)],"packets":dict(sorted(data.items()))}
    (H/"out/bb-g3-variable-shape-upper-boxes.json").write_text(json.dumps(result,indent=2)+"\n")
    print("Zero coefficients in all",len(total),"tagged box channels")

if __name__=="__main__":
    main()
