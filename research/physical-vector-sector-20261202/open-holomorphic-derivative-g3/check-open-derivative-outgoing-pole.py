#!/usr/bin/env python3
"""Exact open-color replay of the ordinary pole, before source subtraction."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from pathlib import Path
import argparse
import json
import sympy as S
from replay_ff_derivative import LEGS, add_color, normal

def unpack(s):
    return tuple(tuple(tuple(x) for x in t) for t in json.loads(s))

def unpack_table(table):
    out=defaultdict(lambda:S.S.Zero)
    for lab,row in table.items():
        for color,p in row.items():
            ck=unpack(color)
            c=Counter(x for t in ck for xs in t for x in xs)
            assert all(c[x]==1 for x in "ABCDE") and all(n==2 for x,n in c.items() if x not in "ABCDE"), (lab,ck)
            out[ck]+=S.sympify(p)
    return normal(out)

def crossed(sums,color_map,slots):
    out=defaultdict(lambda:S.S.Zero)
    for c,v in sums.items():
        k=tuple(tuple(tuple(color_map.get(x,x) for x in xs) for xs in t) for t in c)
        out[k]+=v.xreplace(slots)
    return normal(out)

def trace(sums):
    out=defaultdict(lambda:S.S.Zero)
    add_color(out,sums)
    return normal(out)

@lru_cache(None)
def eps(a):
    if len(set(a))!=3:
        return 0
    return (-1)**sum(a[i]>a[j] for i,j in ((0,1),(0,2),(1,2)))

def contract(ck,colors):
    fs,ds=ck
    labels=sorted({x for t in ck for xs in t for x in xs if x not in colors})
    value=0
    for k in product((1,2,3),repeat=len(labels)):
        env=colors|dict(zip(labels,k))
        if all(env[x]==env[y] for x,y in ds):
            value+=S.prod(eps(tuple(env[x] for x in f)) for f in fs)
    return value

def su2(sums,chosen):
    return S.expand(sum(contract(ck,dict(zip("ABCDE",chosen)))*v for ck,v in sums.items()))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("taylor",type=Path)
    p.add_argument("simplex",type=Path)
    p.add_argument("--mode",choices=["rigid","gauge","sum"],default="rigid")
    p.add_argument("--export",type=Path)
    a=p.parse_args()
    t=json.loads(a.taylor.read_text())
    s=json.loads(a.simplex.read_text())
    assert t==s,"the two graph tables disagree"
    sums=unpack_table(t)
    tr=trace(sums)
    antisym=trace(crossed(sums,{"A":"B","B":"A"},{}))
    assert antisym=={k:-v for k,v in tr.items()}
    l0,v1,v2=[LEGS[i][f] for i,f in enumerate(("L","V","V"))]
    q,p1,p2=[LEGS[i]["p"] for i in range(3)]
    bose=dict(zip((*v1,*p1,*v2,*p2),(*v2,*p2,*v1,*p1)))
    assert trace(crossed(sums,{"D":"E","E":"D"},bose))==tr
    variables=(*l0,*v1,*v2,*q,*p1,*p2)
    for v in sums.values():
        for mon in S.Poly(v,*variables).monoms():
            assert [sum(mon[i:i+4]) for i in (0,4,8)]==[1,1,1] and sum(mon[12:])==2
    probe=su2(sums,(1,2,3,3,3))
    aa,bb=S.symbols("a b")
    sub=dict.fromkeys(variables,0)
    sub.update({l0[2]:1,v1[0]:1,v2[0]:1,p1[1]:aa,p2[1]:bb})
    old=S.expand(probe.xreplace(sub))
    curvature_coefficient={"rigid":-5,"gauge":S.Rational(5,2),"sum":-S.Rational(5,2)}[a.mode]
    assert old==curvature_coefficient*aa*bb,old
    print(f"{a.mode} pole: {len(t)} graph records and {sum(map(len,t.values()))} color/polarization polynomials; {len(sums)} raw contractions, {len(tr)} trace words")
    print("old Cartan amplitude",old)
    curv1=p1[1]*v1[0]-p1[0]*v1[1]
    curv2=p2[1]*v2[0]-p2[0]*v2[1]
    gluino=q[1]*l0[2]-q[0]*l0[3]
    long=S.expand(probe.xreplace(dict(zip(v1,p1))))
    longitudinal_coefficient={"rigid":-S.Rational(1,2),"gauge":-S.Rational(1,4),
                              "sum":-S.Rational(3,4)}[a.mode]
    assert probe==S.expand(curvature_coefficient*l0[2]*curv1*curv2+
                           longitudinal_coefficient*gluino*(v1[0]*curv2+v2[0]*curv1))
    assert long==S.expand(longitudinal_coefficient*gluino*p1[0]*curv2)
    print("unrestricted neutral Cartan first-vector longitudinal residual monomials:",len(S.Poly(long,*variables).terms()) if long else 0)
    for config in ((1,2,1,1,3),(1,2,3,3,3)):
        val=su2(sums,config)
        factor=l0[2]*v1[0]*v2[0]*q[1]**2
        print("gluino double derivative",config,val.coeff(factor))
    if a.export:
        a.export.write_text(json.dumps([[c,str(v)] for c,v in sorted(sums.items())],indent=0)+"\n")

if __name__=="__main__":
    main()
