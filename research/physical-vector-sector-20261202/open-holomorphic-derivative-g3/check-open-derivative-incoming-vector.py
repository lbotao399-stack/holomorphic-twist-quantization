#!/usr/bin/env python3
"""Compare independent incoming three-vector UV integrations and check their Ward image."""
import argparse
import importlib.util
from itertools import permutations
import json
from pathlib import Path
import sympy as S

directory = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("antifield_check", directory / "check-open-derivative-antifield-incoming.py")
A = importlib.util.module_from_spec(spec)
spec.loader.exec_module(A)
O = A.O

def read(p):
    return json.loads(p.read_text())

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("tables", type=Path)
    parser.add_argument("--ward-tables", type=Path, default=directory/"out")
    parser.add_argument("--part", choices=("partial","connection"))
    opts = parser.parse_args()
    out = opts.ward_tables
    v = [A.LEGS[i]["V"] for i in range(3)]
    p = [A.LEGS[i]["p"] for i in range(3)]
    l = A.LEGS[0]["L"]
    variables = (*v[0], *v[1], *v[2], *p[0], *p[1], *p[2])
    neutral = (1,2,3,3,3)
    neutral_varied = []
    incoming = []
    for part, expected in (("partial",1),("connection",-S.Rational(7,2))):
        if opts.part and part != opts.part:
            continue
        left, right = (read(opts.tables/f"{method}-{part}.json") for method in ("taylor", "simplex"))
        assert left == right
        rows = O.unpack_table(left)
        incoming.append(rows)
        tr = O.trace(rows)
        assert tr and O.trace(O.crossed(rows, {"A":"B","B":"A"}, {})) == {k:-e for k,e in tr.items()}
        for e in rows.values():
            for mon in S.Poly(e,*variables).monoms():
                assert [sum(mon[i:i+4]) for i in (0,4,8)] == [1,1,1] and sum(mon[12:]) == 2
        for perm in permutations(range(3)):
            slots = dict(zip(variables, tuple(x for j in perm for x in v[j])+tuple(x for j in perm for x in p[j])))
            colors = {x:"CDE"[j] for x,j in zip("CDE",perm)}
            assert O.trace(O.crossed(rows, colors, slots)) == tr, (part, perm)
        neutral_tensor = O.su2(rows, neutral)
        if part in ("connection","partial"):
            curvature = [p[i][1]*v[i][0] - p[i][0]*v[i][1] for i in range(3)]
            shape = sum(v[i][0]*curvature[(i+1)%3]*curvature[(i+2)%3] for i in range(3))
            predicted = S.Rational(7,4) if part == "connection" else -S.Rational(1,2)
            assert S.expand(neutral_tensor - predicted*shape) == 0, (part, S.factor(neutral_tensor - predicted*shape))
        if part == "connection":
            cross = v[0][0]*v[1][0]*v[2][0]*p[0][1]*p[1][1]
            pure = v[0][0]*v[1][0]*v[2][0]*p[0][1]**2
            for action, mix, square in (("3g",S.Rational(3,2),-S.Rational(5,3)),
                                         ("4g",S.Rational(2,3),-S.Rational(1,3)),
                                         ("3g|3g",-S.Rational(5,12),S.Integer(2))):
                family = O.su2(O.unpack_table({k:w for k,w in left.items()
                                              if k.startswith(f"connection {action} :: ")}), neutral)
                assert (family.coeff(cross),family.coeff(pure)) == (mix,square)
        varied = -2*neutral_tensor.xreplace(dict(zip(v[0],(l[2],l[3],0,0))))
        a,b,c = S.symbols("a b c")
        subs = dict.fromkeys((*l,*v[1],*v[2],*p[0],*p[1],*p[2]),0)
        subs.update({l[2]:1,v[1][0]:b,v[2][0]:1,p[0][1]:a,p[1][0]:b,p[2][1]:c})
        assert S.expand(varied.xreplace(subs)).coeff(a*b*c) == expected
        neutral_varied.append(varied)
        print(part, len(left), sum(map(len,left.values())), len(rows), len(tr), "neutral longitudinal", expected)
    if opts.part:
        return
    def pole(suffix):
        return O.su2(O.unpack_table(read(out/f"open-relative-{suffix}-simplex.json")), neutral)
    field = sum(neutral_varied)
    anti = pole("incoming-antifield").xreplace({A.LEGS[0]["D"]:A.equation()})
    rigid, gauge = pole("outgoing-rigid"),pole("outgoing-gauge")
    residual = S.expand(field + anti - rigid - gauge)
    if residual:
        print("General neutral residual (bare incoming field + EOM minus bare outgoing):", S.factor(residual))
        raise AssertionError("general neutral match incomplete")
    print("General neutral match, before imposing gluino equation of motion or longitudinal vectors.")
    colors = (1,2,1,1,3)
    double_long = dict(zip((*v[1],*v[2]),(*p[1],*p[2])))
    gluino_replacement = dict(zip(v[0],(l[2],l[3],0,0)))
    field = S.expand(sum(-2*O.su2(r,colors).xreplace(gluino_replacement)
                         for r in incoming).xreplace(double_long))
    def noncommuting(suffix):
        return O.su2(O.unpack_table(read(out/f"open-relative-{suffix}-simplex.json")), colors)
    anti = S.expand(noncommuting("incoming-antifield").xreplace({A.LEGS[0]["D"]:A.equation()}).xreplace(double_long))
    outgoing = S.expand((noncommuting("outgoing-rigid")+noncommuting("outgoing-gauge")).xreplace(double_long))
    det = p[1][0]*p[2][1] - p[1][1]*p[2][0]
    eom = p[0][1]*l[2] - p[0][0]*l[3]
    sum_vector = p[1][0]+p[2][0]
    assert field == S.expand(eom*det*(89*p[0][0]-88*sum_vector)/24)
    assert anti == S.expand(eom*det*(-105*p[0][0]+94*sum_vector)/24)
    assert field+anti == outgoing == S.expand(eom*det*(-S.Rational(2,3)*p[0][0]+sum_vector/4))
    print("Noncommuting two-longitudinal source-pole match, with the independent linear antifield term.")


if __name__ == "__main__":
    main()
