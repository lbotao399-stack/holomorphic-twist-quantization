"""Unit-plane BMHV graph projection with checked dyadic tensor arithmetic.

Binary64 evaluates additions and multiplications of small dyadic integers
exactly. Before every tensor or denominator convolution a bound on the
integer sum (at a common power-of-two denominator) is verified. Wick weights,
Schwinger masters, forest subtractions and the final sum use fractions.
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations,product
from math import factorial,prod
from multiprocessing import Pool
from pathlib import Path
import argparse,gzip,json,os
import numpy as np
import dr_ghost as dr
import dr_project as col
import eng2 as en
HERE=Path(__file__).resolve().parent

def grid(ar):
    ar=np.asarray(ar)
    a=np.asarray(ar.real);b=np.asarray(ar.imag)
    bound=max(float(np.max(np.abs(a))),float(np.max(np.abs(b))))
    if bound==0:return (0,0)
    for k in range(36):
        if np.all(np.rint(a)==a) and np.all(np.rint(b)==b):
            return k,int(np.ceil(bound*(2**k)))
        a=a*2;b=b*2
    raise ArithmeticError("tensor left the checked dyadic grid")

def polygrid(pt):
    scale=0;bound=0
    for v in pt.t.values():
        k,b=grid(v)
        nk=max(k,scale)
        bound=max(bound<<(nk-scale),b<<(nk-k));scale=nk
    return scale,bound
def certify(g1,g2,ways):
    n,a=g1;m,b=g2
    # The l1 bound includes both real products and complex BLAS evaluation.
    assert 8*a*b*ways < 2**52 and n+m<38,(g1,g2,ways)

class Checked(en.E2):
    def mul(self,A,B,contract=()):
        dims=prod(next(iter(A.t.values())).shape[A.axes.index(x)] for x,y in contract) if A.t else 1
        certify(polygrid(A),polygrid(B),max(1,min(len(A.t),len(B.t)))*dims)
        return super().mul(A,B,contract)
    def denom(self,base,shift,slot,massive):
        # All entries of the linear shifts are integers, and MH h lies on the
        # half-integer grid. At fixed Taylor order t, the coefficients are sums
        # of at most 32^t products of quadratics with coefficients bounded by 16.
        # Use the checked polynomial operations as well, including at the last sum.
        if not massive:return super().denom(base,shift,slot,massive)
        z=(0,)*self.NE
        B=self.momvec((*base,z),'u');V=self.momvec(shift,'v');W=self.momvec(shift,'w')
        X=self.mul(B,V,[('u','v')]);Y=self.mul(V,W,[('v','w')])
        for k in set(X.t)|set(Y.t):X.t[k]=2*X.t.get(k,0)+Y.t.get(k,0)
        X.t={k:v for k,v in X.t.items() if v!=0}
        d=[0,0,0];d[slot]=1
        term=en.PT([],{(tuple(d),self.zero_k,self.zero_e):np.array(1+0j)})
        out=dict(term.t)
        for i in range(self.MAXT):
            step=self.mul(term,X);term=en.PT([],{})
            for (dd,ke,he),v in step.t.items():
                den=list(dd);den[slot]+=1
                key=tuple(den),ke,he
                assert key not in out  # distinct Taylor orders have distinct denominator powers
                if v:term.t[key]=-v
            out.update(term.t)
        return en.PT([],out)

oldvmul=en.vmul
oldsubst=en.subst_pt
def checked_vmul(A,D,keep):
    if len(A[0]) and len(D[0]):
        certify(grid(A[1]),grid(D[1]),min(len(A[0]),len(D[0])))
        # A key occupies at most 64 bits. At 13 digits only the highest
        # radix-32 digit may overflow; an interval shorter than 16 is injective.
        assert A[0].shape[1]==13
        assert np.ptp(A[0][:,0])+np.ptp(D[0][:,0])<16
    return oldvmul(A,D,keep)
def checked_subst(E,P,kind,name):
    n,b=polygrid(P)
    # On either inner routing every monomial grows by at most 2^degree.
    assert b*max(1,len(P.t))*2**max((sum(k[1]) for k in P.t),default=0)<2**51
    return oldsubst(E,P,kind,name)
en.vmul=checked_vmul;en.subst_pt=checked_subst

class ExactLoop(en.TwoLoop):
    def __init__(self,word):
        init=dr.integrator(word);E=init.E
        super().__init__(2,E.EMAX,P0=E.P0)
        self.E=Checked(2,E.EMAX,E.P0)
        self.external_components=[2+k if field=='L' else None for k,(field,_,_) in enumerate(dr.external(word))]
        self.small_frontier=True;self.rational_weight=True;self.separate_forests=True
    def accumulate_series(self,acc,arr,ser,factor):
        ar,ai=Q(float(arr.real)),Q(float(arr.imag))
        # evaluate receives weight=1, hence wick_weight is only the integer sign.
        w=complex(self.wick_weight)
        assert w.imag==0 and w.real in (-1,1)
        w=self.prefactor*int(w.real)*Q(factor)
        ar*=w;ai*=w
        for k,poly in ser.c.items():
            if k>0:continue
            for mono,val in poly.items():
                key=(k,mono);a,b=acc.get(key,(0,0))
                acc[key]=(a+ar*val,b+ai*val)

@lru_cache(None)
def loop(word):return ExactLoop(word)
@lru_cache(None)
def colour_coeff(key):
    f,d=key
    return [[col.planar(f,d,k,r) for r in (False,True)] for k in ('ABE','EAB','BEA')]

def evaluate(job):
    word,part,si,ids,ti=job
    tl=loop(word);external=dr.external(word);out=[]
    tl.prefactor=Q(-1 if part else 1,prod(factorial(n) for n in Counter(ids).values()))
    for terms,edges,ext,_ in dr.contractions(job):
        row=dr.json_graph(terms,edges,ext);row['part']=('E','Delta0')[part]
        colour=tl.ring.colour(terms,edges,ext,external)
        # A closed colour loop or a traceless commutator may kill the graph before any loop integral.
        vals=[]
        if colour and any(x for a in colour_coeff(colour[1]) for x in a):
            acc={}
            en.evaluate(tl,terms,edges,ext,external,1,acc)
            for grp,cks in acc.items():
                for ck,ds in cks.items():
                    coeff=colour_coeff(ck)
                    for he,pa in ds.items():
                        for (order,mono),(re,im) in pa.items():
                            if not re and not im:continue
                            vals.append([grp,he,order,mono,str(re),str(im),coeff])
            if len(tl.dcache)>200:tl.dcache.clear()
        row['projected']=vals;out.append(row)
    return out
def chunk(arg):
    sub,k,dest=arg;p=dest/f'{k:04d}.jsonl.gz'
    if p.exists():return
    tmp=p.with_suffix('.tmp')
    with gzip.open(tmp,'wt') as f:
        for job in sub:
            for row in evaluate(job):f.write(json.dumps(row,separators=(',',':'))+'\n')
    os.replace(tmp,p)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('word');p.add_argument('dest',type=Path);p.add_argument('--workers',type=int,default=2);p.add_argument('--chunks',nargs='+',type=int)
    a=p.parse_args();a.dest.mkdir(parents=True,exist_ok=True);jobs=list(dr.jobs(a.word))
    cs=[(jobs[i:i+16],i//16,a.dest) for i in range(0,len(jobs),16) if a.chunks is None or i//16 in a.chunks]
    print(len(cs),'chunks',flush=True)
    if a.workers==1:
        for c in cs:chunk(c)
    else:
        with Pool(a.workers,maxtasksperchild=3) as pool:
            for _ in pool.imap_unordered(chunk,cs,chunksize=1):pass
