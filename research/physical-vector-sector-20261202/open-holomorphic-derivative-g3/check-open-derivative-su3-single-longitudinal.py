#!/usr/bin/env python3
"""Exact SU(3) color reduction and the signed nonlinear antifield test."""
import argparse
import importlib.util
from itertools import product
import json
from pathlib import Path

directory = Path(__file__).resolve().parent

def local(name,file):
    spec=importlib.util.spec_from_file_location(name,directory/file)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

R=local("root","check-open-derivative-root-charges.py")
U=local("vsource","check-open-derivative-incoming-vector.py")
A,O,S=U.A,U.O,U.S

def bracket(a,b,c):
    return S.Rational(R.SU3.get((a,b,c),0))

def metric(a,b):
    return (3 if a==8 else 1) if a==b else 0

def casimir_tensor(a,b):
    return sum(bracket(a,i,j)*bracket(b,i,j)/(metric(i,i)*metric(j,j))
               for i,j in product(range(1,9),repeat=2))

def double_bracket(a,b,c,d):
    return sum(bracket(a,b,i)*bracket(c,d,i)/metric(i,i) for i in range(1,9))

def lower_table(read):
    total={}
    for row in read.values():
        for k,v in row.items():
            key=R.freeze(json.loads(k))
            total[key]=total.get(key,0)+S.sympify(v)
    return {k:S.expand(v) for k,v in total.items()}

def color_four(key,colors,cs):
    f,d=key
    if d:
        delta,=d
        v=metric(*(colors[x] for x in delta))
        return v*cs[colors[f[0][0]],colors[f[1][0]]]
    return double_bracket(*(colors[x] for row in f for x in row[:2]))

def exact_lower(t):
    antif=A.LEGS[0]["D"]
    p,q=(A.LEGS[i]["p"] for i in (1,0))
    v=A.LEGS[1]["V"]
    F=p[1]*v[0]-p[0]*v[1]
    common=S.I*antif*F
    pols={k:S.cancel(u/common) for k,u in t.items()}
    entries=range(1,9)
    cs={(x,y):casimir_tensor(x,y) for x,y in product(entries,repeat=2)}
    assert all(cs[x,y]==3*metric(x,y) for x,y in cs)
    for a,b,c,d in product(entries,repeat=4):
        colors=dict(zip("ABCD",(a,b,c,d)))
        raw=sum(color_four(k,colors,cs)*v for k,v in pols.items())
        pair_metric=metric(a,c)*metric(b,d)-metric(a,d)*metric(b,c)
        target=-(27*q[0]-26*p[0])*pair_metric/4-(3*q[0]-2*p[0])*double_bracket(a,b,c,d)/4
        assert S.expand(raw-target)==0, (a,b,c,d)
    return pols,cs

def evaluate(t,colors):
    # Two occurrences of the rescaled eighth generator require dividing by 3.
    return S.expand(sum(S.Rational(R.contract(k,colors,3))*v for k,v in t.items())/3)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("out",type=Path)
    args=ap.parse_args()
    out=args.out
    def read(f):
        return U.read(out/f)
    pols,cs=exact_lower(lower_table(read("open-relative-incoming-antifield-quadratic-simplex.json")))
    print("All 4096 lower color assignments agree.")
    q,p1,p2=[A.LEGS[j]["p"] for j in range(3)]
    l,v1,v2=[A.LEGS[j][k] for j,k in enumerate(("L","V","V"))]
    h0=A.LEGS[0]["V"]
    gaugino_variation=dict(zip(h0,(l[2],l[3],0,0)))
    longitudinal=dict(zip(v1,p1))
    F2=p2[1]*v2[0]-p2[0]*v2[1]
    euler_spin = p1[1]*l[2]-p1[0]*l[3]
    # The antisymmetric Grassmann derivative of the 1/2 Majorana
    # cubic removes its symmetry factor, keeping +C_(3,1,2).
    # Compare its spin tensor to the linear kinetic Euler vertex.
    cv=A.MD.CV
    vertex=A.MD.gaugino_gluon().terms[0].tensor
    for mu in range(4):
        for sp in range(4):
            assert S.nsimplify(vertex[cv.L_MINUS,mu,sp]+vertex[sp,mu,cv.L_MINUS]) == S.nsimplify(A.MD.g)*(cv.C4*cv.GAMMA[mu])[cv.L_MINUS,sp]
    a=q[0]+p1[0]
    b=p2[0]
    stripped=S.expand(sum(S.Rational(color_four(k,dict(zip("ABCD",(3,8,3,8))),cs)/3)
                         *v for k,v in pols.items())).xreplace({q[0]:a,p1[0]:b})
    assert S.expand(stripped+(27*a-26*b)/4)==0
    lower = S.expand(stripped*euler_spin*F2)
    chosen=(3,8,2,1,8)
    incoming=O.unpack_table(read("open-relative-vvv/simplex-partial.json")
                                |read("open-relative-vvv/simplex-connection.json"))
    field = (-2*evaluate(incoming,chosen).xreplace(gaugino_variation)).xreplace(longitudinal)
    anti = evaluate(O.unpack_table(read("open-relative-incoming-antifield-simplex.json")),chosen)
    anti = anti.xreplace({A.LEGS[0]["D"]:A.equation()}).xreplace(longitudinal)
    outgoing=sum(evaluate(O.unpack_table(read(f"open-relative-outgoing-{k}-simplex.json")),chosen)
                 for k in ("rigid","gauge")).xreplace(longitudinal)
    print("Lower nonlinear antifield pole",S.factor(lower))
    print("Field minus outgoing plus upper anti",S.factor(field+anti-outgoing))
    expected_upper = (21*a-20*b)*euler_spin*F2/4
    assert S.expand(field+anti-outgoing-expected_upper)==0
    source = S.expand(field+anti+lower-outgoing)
    print("Source-sector residual",S.factor(source))
    # Independent bulk bracket from the pinned canonical and coupling rescalings.
    # The quadratic source has rescaling weight +1, and the cubic has
    # 3/2 from its three slots and -3/2 from its single explicit g.
    # The rigid variation of the covariant source tree contains a
    # commutator with the linear curvature of the longitudinal vector,
    # hence zero here; its rescaling preserves that zero.
    # The remaining bare bulk bracket is +C_adj*s0 of the quadratic
    # source. Its signed lower tree is i(a-b)/2 before the Euler variation.
    cas = cs[3,3]
    tree = (a-b)*euler_spin*F2/2
    bulk = S.expand(cas*tree)
    assert S.expand(source+bulk)==0
    print("Bare bulk pole bracket",S.factor(bulk))
    print("Full ordinary source/bulk pole cancellation on the rank-two witness.")

if __name__=="__main__":
    main()
