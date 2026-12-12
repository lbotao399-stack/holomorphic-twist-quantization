#!/usr/bin/env python3
"""Direct relative-source nonlinear exterior Ward sewings with open SU(2) colors."""
import argparse, json
from collections import Counter, defaultdict
from importlib.machinery import SourceFileLoader
from itertools import combinations, permutations, product
from math import comb, prod
from multiprocessing import Pool
from pathlib import Path
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
M=load("check-open-derivative-g4-ordinary-mixed-lower")
O=load("replay-open-derivative-g3-nonlinear-lower")
V=M.P.V
C=O.C
B=C.B
F=M.F
I=O.I
SLOT3=(1,2,3)
def dyadic(z):return V.R.M.R.dyadic(z)
def f(a,b,c):return int(C.OUT.O.eps((a,b,c)))
def canonical(r):return tuple(sorted(r,key=lambda a:(any(a),a)))

def quartic(colors,pol):
    vertex=C.G.P.F.R.R.g4
    t=next(t for t in vertex.terms if not any(x.hat for x in t.slots))
    result=[]
    for e in np.eye(4,dtype=int):
        vars=(e,*pol)
        out=0j
        for i,j,k,l in permutations(range(4)):
            cs=[colors[x] for x in (i,j,k,l)]
            w=sum(f(a,*cs[:2])*f(a,*cs[2:]) for a in SLOT3)
            if not w:continue
            out+=w*np.einsum("abcd,a,b,c,d->",t.tensor,vars[i],vars[j],vars[k],vars[l])
        # Coefficient of four distinct fields in the commutator square.
        def comm(i,j):
            u,v=vars[i],vars[j]
            return np.einsum("a,mn->amn",[f(a,colors[i],colors[j]) for a in SLOT3],
                             np.outer(u,v)-np.outer(v,u))
        direct=0j
        for j in (1,2,3):
            k,l=[i for i in (1,2,3) if i!=j]
            direct-=np.sum(comm(0,j)*comm(k,l))/2
        assert out==direct,(colors,out,direct)
        result.append(out)
    return np.array(result,dtype=complex)

def jobs():
    p,_,c=V.settings(4)
    v=V.R.settings(4)[1]
    A0,B0,*colors=c
    total=p.sum(axis=0)
    sig=np.array([C.M.C4@g for g in C.M.GAM])
    for i,j in combinations(range(4),2):
        for a in SLOT3:
            if i==0:
                z=f(a,colors[j],colors[0])
                k,l=[x for x in range(1,4) if x!=j]
                pp=np.array((p[0]+p[j],p[k],p[l]))
                spin=(np.einsum("m,mab->ab",v[j],sig)@v[0])
                cc=(A0,B0,a,colors[k],colors[l])
                data=[(name,(v[k],v[l]),z*spin[i])
                      for name,i in (("source-minus",1),("bulk-minus",1),
                                     ("bulk-plus",0),("gauge-minus",1),("gauge-plus",0))]
            else:
                z=f(a,colors[i],colors[j])
                k=next(x for x in SLOT3 if x not in (i,j))
                pp=np.array((p[0],p[i]+p[j],p[k]))
                cc=(A0,B0,colors[0],a,colors[k])
                glu=np.zeros(4,complex)
                for t in (0,1):glu[t]=-2*v[i]@C.X.U.jrigid(t).terms[0].tensor@v[j]
                q=(-p[i]-p[j],p[i],p[j])
                vg=np.array(tuple(map(complex,O.K.vector_gradient(q,(v[i],v[j])))))
                assert all(vg==O.vgrad(q,(v[i],v[j])))
                data=[("gluino-pair",(v[0],glu,v[k]),z),("vector-antifield",(v[0],vg,v[k]),z)]
            assert all(pp.sum(axis=0)==total)
            for name,pol,w in data:
                if w and all(np.any(x) for x in pol):
                    yield f"{i}{j}",name,pp,pol,w,cc
    for a in SLOT3:
        g=quartic((a,*colors[1:]),v[1:])
        if np.any(g):
            pp=np.array((p[0],p[1:].sum(axis=0)))
            assert all(pp.sum(axis=0)==total)
            yield "123","vector-antifield",pp,(v[0],g),1,(A0,B0,colors[0],a)

class Ring(B.Ring):
    run=M.P.Q.T.Ring.run
    def __init__(self,mom,pol,coef,colors,isuv):
        self.isuv=isuv
        super().__init__(C.M.Model,M.P.UV(mom,5-len(mom)) if isuv else M.P.Numerator(mom))
        self.mom,self.pol,self.coef,self.colors=mom,pol,coef,colors
        self.rows=defaultdict(lambda:defaultdict(complex))
        self.used=0
    def evaluate(self,terms,legs,lines,assign,ext,result):
        if len(terms)==1:return  # scaleless one-propagator cycle
        c=self.colour(terms,lines,assign,ext)
        if c is None:return
        w=self.coef*C.weight(c[1],self.colors)
        if not w:return
        rr=np.zeros((len(terms),len(self.mom)),dtype=int)
        for (i,_),j in assign.items():
            if i:rr[i:,ext[j][1]]+=1
        rt=canonical(tuple(map(tuple,(rr@self.mom).tolist())))
        if len(set(rt))<2:return
        out=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,terms,legs,lines,assign,ext,out)
        for k,v in out.get(c[1],{}).items():
            for tag,x in v.items():
                if tag>1:continue
                for pol in self.pol:x=np.tensordot(x,pol,axes=(0,0))
                assert not np.ndim(x)
                if self.isuv:
                    self.rows[rt][tag]+=w*x
                else:
                    n,p,h=k
                    assert n==len(rt)
                    self.rows[rt][p,h,tag]+=w*x
        self.used+=1

def simplex_local(r,coeff):
    # Shift by the exact Feynman-parameter centroid, retaining all radial
    # orders that can give a pole, including superficially power-divergent terms.
    n=len(r)
    group=[defaultdict(lambda:defaultdict(lambda:S.S.Zero)) for _ in (0,1)]
    for (e,h,t),z in coeff.items():
        assert h%2==0 and t in (0,1)
        for k in product(*(range(0,a+1,2) for a in e)):
            j=(sum(k)+h)//2
            pole_order=2+j-n
            if pole_order<0:continue
            amp=S.Rational(prod(B.dfact(a-1)*comb(b,a) for a,b in zip(k,e)),
                           2**j)*z/S.factorial(n-1)
            group[t][pole_order][tuple(b-a for a,b in zip(k,e))]+=amp
    return [S.expand(I.exact_pole(r,g)*(1 if t==0 else -2)) for t,g in enumerate(group)]

def arcs(job):
    label,family,mom,pol,coef,colors=job
    srcs=C.census(box_only=False,order=len(mom),barred=False)
    numerators=defaultdict(lambda:defaultdict(lambda:S.S.Zero))
    uv=defaultdict(lambda:[S.S.Zero,S.S.Zero])
    counts=Counter()
    for name,src,seq,ext in srcs:
        if name!=family:continue
        assert len(pol)==sum(B.HAS_AXIS[f] for f,_,_ in ext),(pol,ext)
        for isuv in (False,True):
            obj=Ring(mom,pol,coef,colors,isuv)
            obj.run(src,seq,ext,order=len(mom))
            for r,row in obj.rows.items():
                if isuv:
                    for t,k in sorted(row.items()):
                        uv[r][t]+=dyadic(k)*(1 if t==0 else -2)/M.P.D.ANGULAR_SCALE
                else:
                    for t,k in sorted(row.items()):numerators[r][t]+=dyadic(k)
            counts["uv" if isuv else "raw"]+=obj.used
    checks=0
    allvalues=[S.S.Zero]*3
    out=[]
    for r in sorted(uv.keys()|numerators.keys()):
        coeff={x:z for x,z in numerators[r].items() if z}
        local=simplex_local(r,coeff)
        assert local==list(map(S.expand,uv[r])),(label,family,r,local,uv[r])
        checks+=1
        terms=tuple((p,str(z)) for (p,h,t),z in sorted(coeff.items()) if t==0 and z)
        assert all(h==0 for (p,h,t),z in coeff.items() if t==0)
        counted=Counter(r)
        if len(counted)!=len(r):
            assert len(counted)==len(r)-1 and max(counted.values())==2
            soft=next(q for q,p in counted.items() if p==2)
            for t in (0,1):
                assert S.expand(sum(z*np.prod([(-q)**k for q,k in zip(soft,e)],dtype=object)
                                    for (e,h,w),z in coeff.items() if h==0 and w==t))==0,(label,family,r,t)
        p,f=(F.reduce(r,terms) if terms else (S.S.Zero,S.S.Zero))
        assert local[0]==p==f.coeff(F.LOG),(label,family,r,local,p,f)
        cut=None
        exact_repeated=len(r)==len(counted)+1
        if terms and len(counted)==4:
            cut=M.G.cut(r,terms)
        if terms and len(counted)==3:
            cut=M.triple_cut(r,terms) if exact_repeated else triangle(r,terms)
        master=F.scalar_symbol(tuple(counted)) if cut is not None else None
        if master is not None:assert S.expand(f.coeff(master)-cut)==0,(label,family,r,master,f.coeff(master),cut)
        if terms or local[1]:
            out.append([r,str(p),str(f),str(local[1]),[str(master),str(cut)] if cut is not None else None])
        for i,x in enumerate((p,f,local[1])):allvalues[i]+=x
    return dict(pair=label,family=family,colors=colors,p= mom.tolist(),exterior_coefficient=str(dyadic(coef)),
                checks=checks,counts=counts,routes=out,total=list(map(str,map(S.expand,allvalues))))

def triangle(r,terms):
    from itertools import product
    from math import comb,prod
    from functools import lru_cache
    d=S.Matrix.hstack(*[S.Matrix(q) for q in r[1:]])
    x=d*(d.T*d).inv()
    p=-x*S.Matrix([q.dot(q)/2 for q in (d[:,0],d[:,1])])
    t=S.eye(4)-x*d.T
    @lru_cache(None)
    def wick(ix):
        if not ix:return S.S.One
        i,*tail=ix
        return sum(t[i,j]*wick(tuple(tail[:k]+tail[k+1:])) for k,j in enumerate(tail))
    s=S.S.Zero
    for ex,z in terms:
        for y in product(*(range(a+1) for a in ex)):
            n=sum(y)
            if n%2:continue
            ix=tuple(i for i,k in enumerate(y) for _ in range(k))
            s+=S.sympify(z)*(-p.dot(p))**(n//2)*wick(ix)/prod(range(2,n+1,2))*prod(
                comb(a,b)*q**(a-b) for a,b,q in zip(ex,y,p))
    return S.expand(s)

def calibrate(ref,hatref):
    old=json.loads(ref.read_text())["rows"]
    new={r["family"]+"-"+r["pair"]:r for r in map(arcs,((str(j),n,np.array(m),p,w,c) for n,j,m,p,w,c in O.jobs()))}
    assert new.keys()==old.keys(),(new.keys(),old.keys())
    for k,v in old.items():
        for z,key in zip(new[k]["total"],("pole","barred_finite")):
            assert S.expand(S.sympify(z)-S.sympify(v[key]))==0,(k,z,v[key])
    if hatref:
        hats=json.loads(hatref.read_text())["rows"]
        assert old.keys()==hats.keys()
        for k,z in hats.items():
            assert [S.sympify(new[k]["total"][i]) for i in (0,2)]==list(map(S.sympify,z)),(k,z,new[k]["total"])
    print("Reproduced g^3 nonlinear pole and finite amplitudes:",len(old),flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("dest",type=Path)
    p.add_argument("--calibrate",type=Path)
    p.add_argument("--calibrate-hats",type=Path)
    p.add_argument("--workers",type=int,default=7)
    p.add_argument("--only",nargs="+")
    a=p.parse_args()
    if a.calibrate:calibrate(a.calibrate,a.calibrate_hats)
    task=[j for j in jobs() if not a.only or j[0] in a.only]
    print("Nonzero exterior sewings:",[(x[0],x[1],x[-1]) for x in task],flush=True)
    rows=[]
    with Pool(a.workers) as pool,a.dest.with_suffix(".routes.jsonl").open("w",buffering=1) as out:
        for r in pool.imap_unordered(arcs,task):
            out.write(json.dumps(r)+"\n")
            rows.append(r)
            print(r["pair"],r["family"],r["total"][0],r["total"][2],len(r["routes"]),flush=True)
    rows.sort(key=lambda r:(r["pair"],r["family"],r["colors"]))
    tot=list(map(str,(S.expand(sum(S.sympify(r["total"][j]) for r in rows)) for j in range(3))))
    a.dest.write_text(json.dumps(dict(rows=rows,total=tot),indent=1)+"\n")

if __name__=="__main__":main()
