"""Exact horizontal and shift ranks on polarized holomorphic densities.

A coordinate is one ordered graded-commutative monomial of jets.
w is symmetric and undifferentiated. c and beta are odd. All b, gamma,
beta tests use a single component. The dimension of the gauge space is
selected per test. No colour invariance imposed (a stronger free check).
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb
from fractions import Fraction

kinds=('c','w','gamma','beta','b')
odd={'c','beta'}

def add(row,words,v):
    signs=[x for x in words if x[0] in odd]
    if v and len(set(signs))==len(signs):
        row[tuple(sorted(words))]+=v*(-1)**sum(a>b for a,b in combinations(signs,2))


def act(word,kind):
    d=defaultdict(int)
    for k,(a,i,x,y) in enumerate(word):
        if kind=='shift':
            if a!='c' or x+y:
                continue
            edge=(-1)**sum(z[0] in odd for z in word[:k])
            new=('w',i,0,0)
        else:
            if a=='w':
                continue
            edge=1
            new=(a,i,x+(kind==0),y+(kind==1))
        add(d,word[:k]+(new,)+word[k+1:],edge)
    return {w:n for w,n in d.items() if n}


def rank(entries):
    # Sparse column echelon over Q
    pivots={}
    for v in entries:
        v={w:Fraction(n) for w,n in v.items() if n}
        while v:
            k=max(v)
            if k not in pivots:
                a=v[k]
                pivots[k]={w:n/a for w,n in v.items()}
                break
            a=v[k]
            for w,n in pivots[k].items():
                m=v.get(w,0)-a*n
                if m:
                    v[w]=m
                else:
                    v.pop(w,None)
    return len(pivots)


@lru_cache(maxsize=256)
def parts(k,total):
    if k==0:
        return ((),) if total==0 else ()
    return tuple((j,)+rest for j in range(total+1) for rest in parts(k-1,total-j))


def words(group,counts,p,q):
    if min(counts+(p,q))<0:
        return []
    c,w,f,t,b=counts
    labels=range(group)
    blocks=[('c',)*c,('gamma',)*f,('beta',)*t,('b',)*b]
    seq=sum(blocks,())
    mon=set()
    xs=parts(len(seq),p)
    ys=parts(len(seq),q)
    for i,j in product(combinations_with_replacement(labels,c),combinations_with_replacement(labels,w)):
        colours=i+(0,)*(f+t+b)
        fixed=tuple(('w',u,0,0) for u in j)
        for a,r in product(xs,ys):
            body=tuple(zip(seq,colours,a,r))
            if len(set(z for z in body if z[0] in odd))==c+t:
                mon.add(tuple(sorted(fixed+body)))
    return sorted(mon)


def divergence(group,counts,p,q):
    return [act(m,r) for r in range(2)
            for m in words(group,counts,p-(r==0),q-(r==1))]


def test(group,counts,p,q,anomaly=False):
    c,w,f,t,b=counts
    left=(c+1,w-1,f,t,b)
    right=(c-1,w+1,f,t,b)
    V=words(group,counts,p,q)
    if not V:
        return 0,0,0
    B=divergence(group,counts,p,q)
    B1=divergence(group,right,p,q)
    outputs=[act(m,'shift') for m in V]
    incoming=[act(m,'shift') for m in words(group,left,p,q)]
    out=rank(B1+outputs)-rank(B1)
    image=rank(B+incoming)
    H=len(V)-out-image
    reps=[{m:1} for m in V if all(k!='w' and (k!='c' or x+y>=1)
                                  for k,i,x,y in m)]
    generated=rank(B+incoming+reps)-image
    assert all(not act(m,'shift') for r in reps for m in r)
    if not anomaly:
        assert H==generated,(group,counts,p,q,H,generated)
    return len(V),H,H-generated


def main():
    for spin in (0,1):
        cases=dim=total=wh=0
        for c,w,f,t,b in product(range(6),range(3),range(3),range(2),range(2)):
            k=(c,w,f,t,b)
            d=c+2*w-2*b-t+spin
            if sum(k)>5 or d<0 or d>5:
                continue
            # Hyperplanes include every split up to dotted exchange.
            group=2 if c+w<=4 else 1
            for p in range(d//2+1):
                nv,h,err=test(group,k,p,d-p)
                if nv:
                    cases+=1
                    dim+=nv
                    total+=h
                    wh+=h if w else 0
        print("spin",spin,"nonempty sectors",cases,"monomials",dim,
              "cohomology",total,"positive-w cohomology",wh)
        assert wh==0 and total>0
    for ng in (1,2,3,4):
        k=(3,0,0,0,0)
        nv,h,err=test(ng,k,1,1,True)
        assert h==err==comb(ng+2,3)
        print("triangle control, ghost colours",ng,"cohomology",h,"symmetric cubic",comb(ng+2,3))

if __name__=='__main__':
    main()
