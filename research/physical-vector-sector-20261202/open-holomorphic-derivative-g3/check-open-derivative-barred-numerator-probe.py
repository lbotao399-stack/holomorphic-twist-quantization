#!/usr/bin/env python3
"""Calibrate the unexpanded barred numerator replay against a prior bubble."""
import importlib.util
import json
from math import prod
from pathlib import Path
import sys
import sympy as S

d=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("probe",d/"replay-open-derivative-barred-numerator-probe.py")
G=importlib.util.module_from_spec(spec);spec.loader.exec_module(G)
U,A,L,O=G.SU,G.SU.A,G.L,G.SU.O

def angular(ke,m):
    if any(k%2 for k in ke):
        return 0
    j=sum(ke)//2
    return prod(S.factorial2(k-1) if k else 1 for k in ke)/(S.Integer(2)**j*S.factorial(m-1))

def bubble(row,sample):
    routing,_,_,terms=row
    assert len(routing)==2 and not any(routing[0])
    q=S.Matrix(sample).T*S.Matrix(routing[1])
    assert q.dot(q)>0
    x=S.Symbol("x")
    loops=S.symbols("loop0:4")
    num=sum(S.sympify(c)*prod((l-x*p)**k for l,p,k in zip(loops,q,ke)) for ke,c in terms)
    pole=finite=0
    for ke,value in S.Poly(num,*loops).terms():
        c=angular(ke,2)
        if not c:
            continue
        r=sum(ke)//2
        assert r in (0,1)
        pol=S.Poly(S.expand(c*value*(-x*(1-x)*q.dot(q))**r),x)
        for (k,),v in pol.terms():
            pole+=v/S.Integer(k+1)
            finite+=v*(S.harmonic(k+1)+S.Rational(1,k+1)+S.harmonic(r))/(k+1)
    return S.simplify(pole),S.simplify(finite)

def main():
    a,b=sys.argv[1:]
    out=Path(b)
    sample=G.SAMPLES[0]
    numer=json.loads(Path(a).read_text())
    endpoints=(out/"open-relative-all-finite-bubbles"/"connection.json")
    pole_table=U.U.read(out/"open-relative-vvv/simplex-connection.json")
    finite_table=U.U.read(endpoints)
    q,p1,p2=[A.LEGS[j]["p"] for j in range(3)]
    l,v1,v2=[A.LEGS[j][k] for j,k in enumerate(("L","V","V"))]
    transformation=dict(zip(A.LEGS[0]["V"],(l[2],l[3],0,0)))
    subs=dict(zip(l,map(S.Integer,G.LS.real)))
    for i,p in enumerate((q,p1,p2)):
        subs.update(zip(p,S.Matrix(L.A4)*S.Matrix(sample[i])))
    subs.update(zip(v1,S.Matrix(L.A4)*S.Matrix(sample[1])))
    subs.update(zip(v2,S.Matrix(L.A4)*S.Matrix(tuple(map(int,G.VS.real)))))
    def reference(table):
        data=O.unpack_table({k:v for k,v in table.items() if k.startswith("connection 3g :: ")})
        val=-2*U.evaluate(data,G.COLOR).xreplace(transformation)
        return S.nsimplify(val.xreplace(subs))
    exact=tuple(S.simplify(sum(v)) for v in zip(*(bubble(row,sample) for row in numer)))
    assert exact == (reference(pole_table),reference(finite_table)), exact
    print("Independent unexpanded bubble: pole and finite rational constant",exact)

if __name__=="__main__":
    main()
