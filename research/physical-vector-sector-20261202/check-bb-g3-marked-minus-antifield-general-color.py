#!/usr/bin/env python3
"""Re-integrate the marked g^3 minus-antifield row with general Lie-algebra color."""
from collections import Counter
from fractions import Fraction
from importlib.machinery import SourceFileLoader
from pathlib import Path
from itertools import product
from functools import lru_cache
import json
import numpy as np
import sympy as S

H = Path(__file__).resolve().parent
M = SourceFileLoader("marked_minus", str(H/"check-bb-g3-marked-minus-antifield-tensor.py")).load_module()
su2_weights = M.C.weights
exterior = "CDE"


def sign(original, ordered):
    assert sorted(original) == sorted(ordered)
    p = [original.index(i) for i in ordered]
    return (-1)**sum(p[i] > p[j] for i,j in ((0,1),(0,2),(1,2)))


@lru_cache(None)
def reduce_color(key):
    """Reduce to C_adj <C,[D,E]>, before any color substitution."""
    triples, deltas = key
    assert M.C.incidences(key,3) and not deltas and len(triples) == 3, key
    es = [set(r)-set(exterior) for r in triples]
    if all(len(t)==2 for t in es):
        c,d,e = [next(r for r in triples if x in r) for x in exterior]
        j, = (set(c)&set(d))
        k, = (set(d)&set(e))
        i, = (set(e)&set(c))
        mult = sign(c,("C",j,i))*sign(d,("D",k,j))*sign(e,("E",i,k))
        return "adjoint triangle", -Fraction(mult,2)
    # Two parallel internal edges plus a trivalent exterior branch.
    for a,b in ((0,1),(0,2),(1,2)):
        inter = es[a]&es[b]
        if len(inter) != 2:
            continue
        i,j = sorted(inter)
        x, = set(triples[a])-inter
        y, = set(triples[b])-inter
        r = triples[3-a-b]
        assert (x in exterior) != (y in exterior)
        u,v = (x,y) if x in exterior else (y,x)
        branch = tuple(u if k == v else k for k in r)
        return "adjoint bubble with branch", Fraction(
            sign(triples[a],(x,i,j))*sign(triples[b],(y,i,j))*sign(branch,tuple(exterior)))
    raise AssertionError(key)


def direct_gl3(key):
    """Direct contraction with the dual E_ji of E_ij on every internal line."""
    triples,deltas = key
    assert not deltas
    unit = np.eye(9,dtype=np.int64).reshape(9,3,3)
    f = np.empty((9,9,9),dtype=np.int64)
    for a,b,c in product(range(9),repeat=3):
        f[a,b,c] = np.trace(unit[a] @ (unit[b] @ unit[c] - unit[c] @ unit[b]))
    labels = dict(zip(exterior,range(3)))
    dual = [3*j+i for i,j in product(range(3),repeat=2)]
    seen = Counter()
    args = []
    for raw in triples:
        tensor = f
        ls = []
        for axis,name in enumerate(raw):
            ls.append(labels.setdefault(name,len(labels)))
            if name not in exterior and seen[name]:
                tensor = np.take(tensor,dual,axis=axis)
            seen[name] += 1
        args.extend([tensor,ls])
    return np.einsum(*args,[0,1,2]), f


def main():
    color = {}
    def weights(key,n):
        assert n==3
        if key not in color:
            kind, q = reduce_color(key)
            assert 2*q==su2_weights(key,n)[0]
            direct, f = direct_gl3(key)
            # With tr(XY) on gl3, tr_ad(ad X ad Y)=6 tr(XY)
            # for traceless X,Y, hence C_adj=-6 on the semisimple factor.
            # The abelian center has zero structure tensor.
            assert (direct==int(-6*q)*f).all()
            color[key]=(kind,q)
        return (color[key][1],)
    M.C.weights = weights
    groups = M.obtain()
    literal = sum((r["finite"] for group in groups.values() for r in group.values()),S.zeros(4))/4
    fixed = json.loads((H/"out/bb-g3-marked-minus-antifield-tensor.json").read_text())
    fixed_tensor = S.Matrix(4,4,list(map(S.sympify,fixed["exterior_gluino_rows_vector_columns"])))
    assert 2*literal==fixed_tensor
    results = {}
    for channel, rows in groups.items():
        results[channel] = {}
        for label,r in rows.items():
            assert list(map(str,2*r["finite"]))==fixed["groups"][channel][label]["tensor"]
            results[channel][label] = {"attachments":r["n"],"tensor_per_Cadj_f":list(map(str,r["finite"]/4))}
    data = {"color_keys":[{"key":k,"topology":t,"weight_per_Cadj_f":str(q)}
                          for k,(t,q) in sorted(color.items())],
            "gl3_dual_basis_full_tensor_passed": True,
            "parameter_and_angular_integrals_match_each_attachment": True,
            "exterior_tensor_per_Cadj_f":list(map(str,literal)),
            "groups":results}
    (H/"out/bb-g3-marked-minus-antifield-general-color.json").write_text(json.dumps(data,indent=2)+"\n")
    print("Color keys",Counter(t for t,q in color.values()))
    print("Literal tensor per C_adj <C,[D,E]>:",literal)

if __name__=="__main__":
    main()
