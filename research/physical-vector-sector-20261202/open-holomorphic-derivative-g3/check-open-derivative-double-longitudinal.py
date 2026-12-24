#!/usr/bin/env python3
"""Double-longitudinal checks of the marked and ordinary outgoing tables."""
import argparse
from collections import defaultdict
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

import sympy as S

q1, q2, p11, p12, p21, p22, l1, l2 = S.symbols("q1 q2 p11 p12 p21 p22 l1 l2")
replacement = {
    **dict(zip(S.symbols("pp0_0 pp0_1 pp1_0 pp1_1 pp2_0 pp2_1"),
               (q1, q2, p11, p12, p21, p22))),
    **dict(zip(S.symbols("Vp1_0 Vp1_1 Vp2_0 Vp2_1 Lb0_0 Lb0_1"),
               (p11, p12, p21, p22, l1, l2))),
}
for prefix in ("pp0", "pp1", "pp2", "Vp1", "Vp2"):
    for index in (2, 3):
        replacement[S.Symbol(f"{prefix}_{index}")] = 0
for index in (2, 3):
    replacement[S.Symbol(f"Lb0_{index}")] = 0

def freeze(color):
    return tuple(tuple(map(tuple, packet)) for packet in color)

# Independent tensor contraction using signed cyclic permutations of (1,2,3).
epsilon = dict(zip(((1,2,3),(2,3,1),(3,1,2),(2,1,3),(3,2,1),(1,3,2)),
                   (1,1,1,-1,-1,-1)))

@lru_cache(None)
def evaluate(color, exterior):
    f, delta = color
    fixed = dict(zip("ABCDE", exterior))
    internal = sorted({x for packet in color for row in packet for x in row} - fixed.keys())
    result = 0
    for values in product(range(1, 4), repeat=len(internal)):
        z = fixed | dict(zip(internal, values))
        if all(z[x] == z[y] for x, y in delta):
            weight = 1
            for row in f:
                weight *= epsilon.get(tuple(z[x] for x in row), 0)
            result += weight
    return result

def projected(rows, exterior):
    ans = 0
    for color, val in rows:
        weight = evaluate(freeze(color), exterior)
        if weight:
            ans += weight * S.sympify(val).xreplace(replacement)
    return S.expand(ans)

def by_family(data, exterior, anti=False):
    grouped = defaultdict(list)
    for label, subrows in data.items():
        family = "+".join(sorted(label.split(" :: ",1)[0].split("|")))
        for key, val in subrows.items():
            grouped[family].append((json.loads(key), val["fin"] if anti else val))
    swapped = (exterior[1], exterior[0], *exterior[2:])
    return {name: projected(rows, exterior) - (projected(rows, swapped) if anti else 0)
            for name, rows in grouped.items()}

def main():
    args = argparse.ArgumentParser()
    for field in ("marked","rigid","gauge","partial","connection"):
        args.add_argument(field, type=Path)
    a = args.parse_args()
    tables = {k: json.loads(v.read_text()) for k,v in vars(a).items()}
    neutral, open_color = (1,2,3,3,3), (1,2,1,1,3)
    neutral_ref = (q2*l1 - q1*l2) * (
        q1*(p11*p22+p12*p21) - 2*q2*p11*p21
        + (p11-p21)*(p11*p22-p12*p21))/24
    marker = l1*p11**2*p22**2
    for colors in (neutral, open_color):
        amplitude = projected(tables["marked"], colors)
        rigid, gauge = (sum(by_family(tables[k], colors).values()) for k in ("rigid","gauge"))
        if colors == neutral:
            assert S.expand(amplitude-neutral_ref) == 0, (S.factor(amplitude), S.factor(neutral_ref))
            assert S.expand(rigid) == S.expand(gauge) == 0
        else:
            eom = q2*l1 - q1*l2
            determinant = p11*p22 - p12*p21
            assert S.expand(rigid + eom*determinant*q1/2) == 0
            assert S.expand(gauge - eom*determinant*(3*p11+3*p21-2*q1)/12) == 0
            assert amplitude.coeff(marker) == -S.Rational(1,8)
        parts = by_family(tables["partial"], colors, True)
        conn = by_family(tables["connection"], colors, True)
        assert S.expand(sum(parts.values())+sum(conn.values())-amplitude) == 0
        expected = ({"3g+3g+gg": -S.Rational(1,4), "3g+gg": S.Rational(1,3),
                     "3g+gg+gg": S.Rational(1,12), "4g+gg": -S.Rational(1,6)}
                    if colors == neutral else
                    {"3g+gg+gg": S.Rational(1,24), "4g+gg": -S.Rational(1,6)})
        for name, group in (("plain derivative", parts), ("connection", conn)):
            found = {k: S.expand(v).coeff(marker) for k,v in group.items()}
            assert {k:v for k,v in found.items() if v} == (expected if group is parts else {})
            print(colors, name)
            for family, polynomial in sorted(group.items()):
                print(family, S.expand(polynomial).coeff(marker))
        print("Outgoing ordinary poles:", S.factor(rigid), S.factor(gauge))
    print("Exact double-longitudinal checks passed.")

if __name__ == "__main__":
    main()
