#!/usr/bin/env python3
"""Open-color relative derivative in a fixed local spin/momentum slice."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import prod
from pathlib import Path
import json

OUT = Path(__file__).resolve().parent / "out"
ORDERS = tuple("".join(p) for p in permutations("CDE"))
MONOMIALS = ((2, 0), (1, 1), (0, 2))
COEFFICIENTS = {
    "C": (-Q(1,6), Q(5,3), -Q(1,6)),
    "D": (-Q(1,6), Q(7,6), Q(1,3)),
    "E": (Q(1,3), Q(7,6), -Q(1,6)),
}


def export_key(word):
    x,y,z=word
    return (("A",x,"x0"),("B",z,"x1"),(y,"x0","x1")), ()


def read(mode):
    data=json.loads((OUT / f"probe-{mode}-powers.json").read_text())
    return {tuple(p):{tuple(map(tuple, json.loads(k)[0])):Q(v) for k,v in d.items()}
            for p,d in data}


def epsilon(a,b,c):
    if len({a,b,c}) != 3:
        return 0
    return (-1)**sum(x>y for x,y in ((a,b),(a,c),(b,c)))


def contraction(triples, assignment):
    vals=[]
    for i,j in product((1,2,3),repeat=2):
        indices=assignment|{"x0":i,"x1":j}
        vals.append(prod(epsilon(*(indices[v] for v in t)) for t in triples))
    return sum(vals)


def current(x,y):
    return tuple(sum(v*epsilon(x,j,z) for j,v in enumerate(y,1)) for z in (1,2,3))


def brackets(word,c):
    v=tuple(int(j==c["A"]) for j in (1,2,3))
    for k in word:
        v=current(c[k],v)
    return -v[c["B"]-1]


def check():
    partial,connection=read("partial"),read("connection")
    tensor={export_key(word)[0]:word for word in ORDERS}
    assert len(tensor)==6
    for p in MONOMIALS:
        assert {tensor[k]:v for k,v in partial[p].items()} == dict.fromkeys(
            ORDERS, Q(1,3) if p==(1,1) else Q(1,6))
    assert [{tensor[k]:v for k,v in connection[p].items()} for p in MONOMIALS] == [
        dict.fromkeys(("EDC","ECD"),-Q(1,2)),
        dict.fromkeys(("DCE","ECD","DEC","EDC"),Q(1,2)),
        dict.fromkeys(("DEC","DCE"),-Q(1,2))]
    for i,p in enumerate(MONOMIALS):
        words=Counter()
        for terms in (partial[p],connection[p]):
            for k,v in terms.items():
                w=tensor[k]
                words[w]+=v
                words[w[::-1]]+=v  # source antisymmetry and three skew adjoint actions
        assert words == Counter({w:COEFFICIENTS[w[1]][i] for w in ORDERS})

    check_tuples={}
    noncommuting=(1,2,1,1,3)
    cartan=(1,2,3,3,3)
    for t in product((1,2,3),repeat=5):
        c=dict(zip("ABCDE",t))
        swap=c|{"A":c["B"],"B":c["A"]}
        for raw,w in tensor.items():
            assert contraction(raw,c) == brackets(w,c)
            assert contraction(raw,swap) == -brackets(w[::-1],c)
        poly=[]
        for i,p in enumerate(MONOMIALS):
            raw=sum(v*(contraction(k,c)-contraction(k,swap))
                    for family in (partial[p],connection[p]) for k,v in family.items())
            compact=sum(COEFFICIENTS[w[1]][i]*brackets(w,c) for w in ORDERS)
            assert compact==raw
            poly.append(compact)
        if t in (noncommuting,cartan):
            check_tuples[t]=poly
    assert check_tuples == {noncommuting:[-Q(1,3),Q(17,6),Q(1,6)],cartan:[0,8,0]}
    print("6 exact color permutations; 729 exact SU(2) momentum-color checks")
    for t,poly in check_tuples.items():
        print(t,tuple(str(x) for x in poly))


if __name__=="__main__":
    check()
