#!/usr/bin/env python3
"""Exact replay of exported polynomials, using the U(N) trace identity.
The upstream loop engine rationalizes its numerical Gaussian coefficients.
This replay is exact over the exported rational coefficients.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
import json
import sympy as S

from lib36 import OUT, LEGS


def load(order, mode, site, kind="partial", direction=0):
    return json.loads((OUT / f"desc-{order}-{mode}-{site}-{kind}-{direction}.json").read_text())


@lru_cache(None)
def trace_poly(fs, ds):
    """Contract internal generators in tr(t_a[t_b,t_c]), tr(t_a t_b)=delta_ab."""
    out = Counter()
    for signs in product((1, -1), repeat=len(fs)):
        coef = 1
        cycles = [list(x) for x in ds]
        for (a, b, c), s in zip(fs, signs):
            cycles.append([a, b, c] if s == 1 else [a, c, b])
            coef *= s
        for x in sorted({x for cyc in cycles for x in cyc if x.islower()}):
            hits = [(i, j) for i, cyc in enumerate(cycles) for j, y in enumerate(cyc) if x == y]
            assert len(hits) == 2, (x, hits, fs, ds)
            (i, a), (j, b) = hits
            if i == j:
                cyc = cycles.pop(i)
                cycles.extend((cyc[a+1:b], cyc[b+1:]+cyc[:a]))
            else:
                v, u = cycles.pop(j), cycles.pop(i)
                cycles.append(u[a+1:]+u[:a]+v[b+1:]+v[:b])
        key = tuple(sorted(min(tuple(cyc[j:]+cyc[:j]) for j in range(len(cyc))) if cyc else ()
                           for cyc in cycles))
        out[key] += coef
    return {k:v for k,v in out.items() if v}


def polys(data):
    out = defaultdict(lambda: S.S.Zero)
    for rec in data.values():
        for cs, x in rec.items():
            assert S.sympify(x["pole"]) == 0, (cs, x["pole"])
            fs, ds = json.loads(cs)
            out[tuple(map(tuple, fs)), tuple(map(tuple, ds))] += S.sympify(x["fin"])
    return {c: S.expand(a) for c, a in out.items() if S.expand(a) != 0}


def add_color(out, data, coef=1):
    for (fs, ds), amp in data.items():
        for k, v in trace_poly(fs,ds).items():
            out[k] += coef * v * amp


def normal(data):
    return {k: S.expand(v) for k,v in data.items() if S.expand(v) != 0}


def exterior_connection(raw, direction):
    out = defaultdict(lambda: S.S.Zero)
    for (fs, ds), amp in raw.items():
        for e in (1, 2):
            n = 3 - e
            rename = lambda x: "inner" if x == "A" else ("DE"[n-1] if x == "D" else x)
            mapped_fs = tuple(tuple(map(rename,f)) for f in fs) + (("A","DE"[e-1],"inner"),)
            mapped_ds = tuple(tuple(map(rename,d)) for d in ds)
            expr = amp.xreplace({x:y for lbl in ("V","p") for x,y in zip(LEGS[1][lbl],LEGS[n][lbl])})
            add_color(out, {(mapped_fs,mapped_ds): LEGS[e]["V"][direction]*expr})
    return out


def verify_connection_component(data):
    monomial = S.sympify("Lb0_0*Vp1_0*Vp2_0*pp1_1*pp2_1")
    result = defaultdict(lambda: S.S.Zero)
    for graph, paths in data.items():
        mark_a = "connection*Ef_lin*f_lin" in graph
        if graph.startswith("gg|gg"):
            family = "two currents"
        elif "gg_hat" in graph:
            family = "mixed triangle, hatted"
        else:
            family = "mixed triangle, barred"
        for colors, entry in paths.items():
            result[mark_a, family, colors] += S.expand(S.sympify(entry["fin"])).coeff(monomial)
    counts = {
        (True, "two currents"): S.Rational(1,2),
        (True, "mixed triangle, barred"): -S.Rational(5,12),
        (True, "mixed triangle, hatted"): -S.Rational(1,12),
        (False,"two currents"): S.Rational(1,2),
        (False,"mixed triangle, barred"): S.Rational(5,12),
        (False,"mixed triangle, hatted"): S.Rational(1,12),
    }
    assert len(result) == 12
    for (mark_a, family, _), value in result.items():
        assert value == counts[mark_a,family]
    print("Selected interior-connection coefficients verified for both external vector assignments.")


def main():
    ext = polys(load(3, "connection-exterior", "A", "connection"))
    inn = polys(load(3, "connection-interior", "A", "connection"))
    check = exterior_connection(polys(load(2, "ordinary", "0")), 0)
    add_color(check,ext,-1)
    assert not normal(check), normal(check)
    print("Exterior connection equals adjoint action on the A index of the g^2 kernel.")
    tr = defaultdict(lambda: S.S.Zero)
    add_color(tr,inn)
    tr = normal(tr)
    assert tr
    verify_connection_component(load(3, "connection-interior", "A", "connection"))
    print("Interior connection is nonzero:",len(tr),"trace words.")
    for site in ("0", "A", "B"):
        for kind in (("partial",) if site=="0" else ("partial","connection")):
            assert not load(3, "bulk", site, kind)

    import sys
    if "--connections-only" in sys.argv:
        return
    left, right, undec = (polys(load(3, "ordinary", site)) for site in ("A","B","0"))
    total_momentum = S.I * sum(LEGS[j]["p"][0] for j in range(3))
    deriv = defaultdict(lambda: S.S.Zero)
    add_color(deriv,left)
    add_color(deriv,right)
    add_color(deriv,{k:total_momentum*v for k,v in undec.items()},-1)
    assert not normal(deriv), normal(deriv)
    print("Partial A + partial B equals the total derivative for all colours and external components.")
    relative = defaultdict(lambda: S.S.Zero)
    add_color(relative,left)
    add_color(relative,right,-1)
    assert (rel := normal(relative))
    print("Partial A - partial B is nonzero:",len(rel),"trace words.")

if __name__ == "__main__":
    main()
