#!/usr/bin/env python3
"""Exact MS-bar tensor moments after collinear one-loop partial fractions."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial, prod
from fractions import Fraction as Q


@lru_cache(None)
def reduce_shifts(powers):
    """Input: sorted tuple of (integer shift, positive denominator power)."""
    if len(powers) <= 2:
        return {powers: Q(1)}
    tri = [t for t,_ in powers[:3]]
    out = defaultdict(Q)
    for i,t in enumerate(tri):
        c = Q(1, prod(t-u for u in tri if u != t))
        lower = tuple((u,j-int(k==i)) for k,(u,j) in enumerate(powers)
                      if j-int(k==i))
        for branch, coefficient in reduce_shifts(lower).items():
            out[branch] += c*coefficient
    return {key:value for key,value in out.items() if value}


def gamma_head(n, b):
    """Order, leading factor and relative finite slope, omitting -b EulerGamma."""
    if n > 0:
        return 0,Q(factorial(n-1)), b*sum((Q(1,j) for j in range(1,n)),Q(0))
    return -1,Q((-1)**(-n),b*factorial(-n)), b*sum((Q(1,j) for j in range(1,1-n)),Q(0))


@lru_cache(None)
def bubble(A,B,r,j,dist_squared):
    """Pairing with Feynman numerator x**j; return pole, constant, log coefficient.

    The log is log(dist_squared/MS_bar_scale**2); 1/(4 pi)^2 is stripped.
    """
    v = 2+r-A-B
    gamma = [gamma_head(-v,1),gamma_head(B+j+v,-1),
             gamma_head(A+v,-1),gamma_head(A+B+j+2*v,-2)]
    order = sum(g[0] for g in gamma[:3])-gamma[3][0]
    assert order >= -1, (A,B,r,j,dist_squared,order)
    pref = Q(dist_squared)**v*prod(g[1] for g in gamma[:3])/gamma[3][1]
    pref /= 2**r*factorial(A-1)*factorial(B-1)
    if order == 0:
        return Q(0),pref,Q(0)
    if order > 0:
        return Q(0),Q(0),Q(0)
    slope = sum(g[2] for g in gamma[:3])-gamma[3][2]
    return pref,pref*slope,-pref


def dfact(n):
    return prod(range(n,0,-2))


@lru_cache(None)
def moment(powers, k_exp, hats, transverse_axis=3):
    """Return {(part, squared shift distance): coefficient} for full scalar integral.

    Hats is the number of hatted loop momentum factors; their precise Wick
    pairing/tensor multiplier is supplied by the caller. Purely scaleless terms
    are zero in dimensional regularization, not individual UV or IR poles.
    """
    out = defaultdict(Q)
    for branch, coefficient in reduce_shifts(powers).items():
        if len(branch) != 2:    # scaleless after shifting
            continue
        (t,A),(u,B) = branch
        if any(n%2 for i,n in enumerate(k_exp) if i!=transverse_axis):
            continue
        dist_squared=(u-t)**2
        num=k_exp[transverse_axis]
        for q in range(0,num+1,2):
            rank=sum(k_exp)-num+q+hats
            assert rank%2==0
            pairings=prod(dfact((q if i==transverse_axis else n)-1)
                           for i,n in enumerate(k_exp))
            for j in range(num-q+1):
                c=(coefficient*pairings*comb(num,q)*comb(num-q,j)*
                   (-t)**(num-q-j)*(t-u)**j)
                a,b,l=bubble(A,B,rank//2,j,dist_squared)
                for key,x in ((("pole",0),a),(("constant",0),b),(("log",dist_squared),l)):
                    out[key]+=c*x
    return {key:value for key,value in out.items() if value}


def validate():
    count=0
    for shape in ((1,2,4),(1,3,8),(2,3,7)):
        for row in permutations(shape):
            shift=[0,row[0],row[0]+row[1],sum(row)]
            for tri in combinations(shift,3):
                co=[Q(1,prod(t-u for u in tri if u!=t)) for t in tri]
                assert [sum(c*t**j for c,t in zip(co,tri)) for j in range(3)]==[0,0,1]
                count+=1
    assert bubble(1,1,0,0,9)==(1,2,-1)
    assert bubble(2,1,0,0,9)==(Q(-1,9),Q(0),Q(1,9))
    assert moment(((0,1),(1,1),(2,1)),(0,0,0,0),0)=={("log",4):Q(1),("log",1):Q(-1)}
    assert moment(((0,1),(1,1)),(0,0,0,1),0)=={
        ("pole",0):Q(-1,2),("constant",0):Q(-1),("log",1):Q(1,2)}
    print(count,"triangle shift identities; four scalar/tensor moment controls passed")


if __name__=="__main__":
    validate()
