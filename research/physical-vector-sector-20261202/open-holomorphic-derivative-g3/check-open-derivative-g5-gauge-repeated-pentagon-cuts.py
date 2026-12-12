#!/usr/bin/env python3
"""Independent generalized four-cuts of a singly repeated massless pentagon."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import combinations
from pathlib import Path
import json
import sympy as S

HERE=Path(__file__).resolve().parent

def load(n):
    return SourceFileLoader(n.replace("-","_"),str(HERE/(n+".py"))).load_module()

I=load("integrate-open-derivative-g5-ordinary-outgoing")
T=load("check-open-derivative-g5-transfer-master-labels")

def coefficient(route, cut, poly):
    """Branch average of the (simple or derivative) multivariate residue."""
    count=Counter(route)
    anchor,*rest=cut
    origin=S.Matrix(anchor)
    shifts=[S.Matrix(x)-origin for x in rest]
    matrix=S.Matrix.hstack(*shifts)
    gram=matrix.T*matrix
    inverse=matrix*gram.inv()
    val=inverse*S.Matrix([-x.dot(x)/2 for x in shifts])
    normal,=matrix.T.nullspace()
    norm=normal.dot(normal)
    q=-val.dot(val)/norm
    assert q
    d=next((i for i,x in enumerate(cut) if count[x]==2),None)
    valprime=inverse*S.Matrix([S.Rational(int(d==i)-int(d==0),2) for i in range(1,4)])
    qprime=(int(d==0)-2*val.dot(valprime))/norm

    # Arithmetic in the two branches t^2=q and first jets in the repeated
    # cut denominator. The normal coordinate derivative is t q'/2q.
    z=(S.S.Zero,S.S.Zero)
    unit=(S.S.One,S.S.Zero)
    def plus(x,y):return x[0]+y[0],x[1]+y[1]
    def neg(x):return -x[0],-x[1]
    def times(x,y):
        a,b=x;c,d=y
        return a*c+b*d*q,a*d+b*c
    def inv(x):
        a,b=x;s=a*a-b*b*q
        assert s
        return a/s,-b/s
    def jmul(x,y):
        return times(x[0],y[0]),plus(times(x[0],y[1]),times(x[1],y[0]))

    mom=[((a-r,b),(u,b*qprime/(2*q))) for a,r,b,u in zip(val,origin,normal,valprime)]
    @lru_cache(None)
    def power(j,n):
        return (unit,z) if not n else jmul(mom[j],power(j,n-1))
    num,deriv=z,z
    for ex,c in poly.items():
        if not c:continue
        pair=((c,S.S.Zero),z)
        for j,k in enumerate(ex):pair=jmul(pair,power(j,k))
        num=plus(num,pair[0]);deriv=plus(deriv,pair[1])
    result=(num,deriv)
    for r,n in count.items():
        if r in cut:continue
        s=S.Matrix(r)-origin
        # D_r = D_anchor + 2(k+anchor)·(r-anchor) + (r-anchor)^2.
        a=s.dot(s)+2*s.dot(val)
        b=2*s.dot(normal)
        dp=(int(d==0)+2*s.dot(valprime),b*qprime/(2*q))
        x=inv((a,b));xp=neg(times(times(x,x),dp))
        for _ in range(n):result=jmul(result,(x,xp))
    # det(dD/dk) is proportional to t at fixed differences. Divide by
    # the corresponding simple-box Jacobian on each branch.
    if d is None:return S.expand(result[0][0])
    return S.expand(result[1][0]-result[0][0]*qprime/(2*q))


def main():
    p=ArgumentParser()
    for n in ("low","high","reduced","out"):p.add_argument(n,type=Path,nargs="?")
    p.add_argument("--fixture",type=Path)
    p.add_argument("--count",type=int,default=4)
    a=p.parse_args()
    if a.fixture:
        assert not any((a.low,a.high,a.reduced,a.out))
        fixture=json.loads(a.fixture.read_text())
        route=tuple(map(tuple,fixture["route"]))
        poly={tuple(e):S.sympify(z) for e,z in fixture["fixture_terms"]}
        got=defaultdict(lambda:S.S.Zero)
        for cut in combinations(sorted(set(route)),4):
            got[T.label(cut)]+=coefficient(route,cut,poly)
        expected={k:S.sympify(z) for k,z in fixture["reduced_box_values"].items()}
        assert dict(got)==expected
        print("Exact fixture residues",len(got),flush=True)
        return
    if not all((a.low,a.high,a.reduced,a.out)):p.error("provide either a fixture or all four paths")
    low,high,red=[json.loads(x.read_text()) for x in (a.low,a.high,a.reduced)]
    bank=I.G.grouped(low["rows"]+high["rows"])
    candidates=[]
    for r,_,bar,*_ in red["rows"]:
        route=tuple(map(tuple,r))
        u=tuple(sorted(set(route)))
        if len(route)!=6 or len(u)!=5:continue
        poly=bank[route][0]
        if any(poly.values()):candidates.append((len(poly),route,bar))
    rows=[]
    for _,route,bar in sorted(candidates)[:a.count]:
        e=S.sympify(bar)
        poly=bank[route][0]
        by_label=defaultdict(lambda:S.S.Zero)
        for cut in combinations(sorted(set(route)),4):
            name=T.label(cut)
            got=coefficient(route,cut,poly)
            by_label[name]+=got
            repeated=any(route.count(r)==2 for r in cut)
            rows.append([route,cut,repeated,name,str(got)])
        for name,got in by_label.items():
            expected=e.coeff(S.Symbol(name))
            assert S.expand(got-expected)==0,(route,name,got,expected)
    assert len(rows)==a.count*5 and {r[2] for r in rows}=={True,False}
    a.out.write_text(json.dumps({"checks":rows},indent=1)+"\n")
    print("Independent repeated-pentagon master residues",len(rows),flush=True)


if __name__=="__main__":
    main()
