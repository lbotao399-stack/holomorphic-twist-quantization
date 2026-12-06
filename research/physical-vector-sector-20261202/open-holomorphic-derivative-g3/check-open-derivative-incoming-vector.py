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
    for part, expected in (("partial",1),("connection",-S.Rational(7,2))):
        if opts.part and part != opts.part:
            continue
        left, right = (read(opts.tables/f"{method}-{part}.json") for method in ("taylor", "simplex"))
        assert left == right
        rows = O.unpack_table(left)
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
        if part == "connection":
            curvature = [p[i][1]*v[i][0] - p[i][0]*v[i][1] for i in range(3)]
            shape = sum(v[i][0]*curvature[(i+1)%3]*curvature[(i+2)%3] for i in range(3))
            assert S.expand(neutral_tensor - S.Rational(7,4)*shape) == 0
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

if __name__ == "__main__":
    main()
