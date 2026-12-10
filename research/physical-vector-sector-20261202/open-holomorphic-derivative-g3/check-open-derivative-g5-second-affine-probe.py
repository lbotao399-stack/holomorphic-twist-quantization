#!/usr/bin/env python3
"""Reproduce the independent exact Euclidean geometry control; no amplitudes."""
from fractions import Fraction
from functools import reduce
from itertools import combinations, permutations
from math import gcd
import json

BASELINE = ((1,0,2,0),(0,1,0,1),(1,-1,1,0),(0,1,0,2),(1,1,-2,1))
SECOND = BASELINE[:2] + ((1,-1,1,1),) + BASELINE[3:]
ZERO = (0,0,0,0)

def add(a,b): return tuple(x+y for x,y in zip(a,b))
def dot(a,b): return sum(x*y for x,y in zip(a,b))

def determinant(rows):
    rows = [list(r) for r in rows]
    prev, sign = 1, 1
    for k in range(len(rows)-1):
        p = next((i for i in range(k,len(rows)) if rows[i][k]), None)
        if p is None:
            return 0
        if p != k:
            rows[k],rows[p]=rows[p],rows[k]
            sign=-sign
        pivot=rows[k][k]
        for i in range(k+1,len(rows)):
            for j in range(k+1,len(rows)):
                value, rem=divmod(pivot*rows[i][j]-rows[i][k]*rows[k][j],prev)
                assert rem==0
                rows[i][j]=value
            rows[i][k]=0
        prev=pivot
    return sign*rows[-1][-1]

def packet(point):
    sums = {mask:reduce(add,(point[i] for i in range(5) if mask>>i&1),ZERO)
            for mask in range(1,32)}
    assert all(dot(x,x)>0 for x in sums.values())
    columns=list(zip(*point))
    relation=[(-1)**j*determinant([row[:j]+row[j+1:] for row in columns]) for j in range(5)]
    norm=gcd(*relation)
    assert norm
    relation=[x//norm * (1 if relation[-1]>0 else -1) for x in relation]
    assert all(dot(row, relation)==0 for row in columns)
    pinch, homogeneous, max_coeff = [], [], Fraction(0)
    for perm in permutations(range(5)):
        shifts=[ZERO]
        for j in perm: shifts.append(add(shifts[-1],point[j]))
        rows=[(1,*r,dot(r,r)) for r in shifts]
        det=determinant(rows)
        if det==0:
            homogeneous.append(perm)
            continue
        coeff=[Fraction((-1)**(i+5)*determinant([r[:5] for j,r in enumerate(rows) if j!=i]),det)
                for i in range(6)]
        assert [dot(col,coeff) for col in zip(*rows)]==[0,0,0,0,0,1]
        pinch.append(abs(det))
        max_coeff=max(max_coeff,*map(abs,coeff))
    blocks={}
    for count in (2,3,4):
        grams=[determinant([[dot(sums[a],sums[b]) for b in pack] for a in pack])
               for pack in permutations(sums,count)
               if all(a&b==0 for a,b in combinations(pack,2))]
        assert min(grams)>0
        blocks[count]=[len(grams),min(grams)]
    return dict(momenta=point,source_momentum=tuple(-x for x in sums[31]),
                distinct_subset_squares=len({dot(x,x) for x in sums.values()}),
                momentum_relation=relation,nonhomogeneous=len(pinch),
                homogeneous=homogeneous,abs_determinants=[min(pinch),max(pinch)],
                max_abs_pinch_coefficient=str(max_coeff),lower_gram_counts_and_minima=blocks)

if __name__=="__main__":
    old,new=packet(BASELINE),packet(SECOND)
    assert old["nonhomogeneous"]==118 and old["homogeneous"]==[(0,2,4,1,3),(3,1,4,2,0)]
    assert new["nonhomogeneous"]==120 and new["abs_determinants"]==[22,146]
    assert new["momentum_relation"]==[3,-13,-4,8,1]
    assert new["lower_gram_counts_and_minima"]=={2:[180,1],3:[390,2],4:[360,1]}
    print(json.dumps({"original":old,"second":new},indent=2))
