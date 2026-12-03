"""Hard one-loop subgraphs and their cographs on the common edge window.

For the rank-two momentum route, the lines left in a one-loop cograph all
have the same momentum up to sign. Keep that momentum fixed in the short
Gaussian. Expanding its exponential gives the Taylor insertions calculated
below. Each term is a product of two independent one-loop integrals.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod
from pathlib import Path
import gzip
import json
import sympy as s
from two_site_schwinger import HERE, determinant, numerator

logT, logLmu2 = s.symbols("logT logLmu2")


@lru_cache(None)
def window(x, powers, mass):
    """Power-zero part, including log T, of int_[1,T]^d u^a/(x+sum u)^m."""
    if not powers:
        assert x > 0
        return s.Rational(1, x**mass)
    total = 0
    for upper in product((0, 1), repeat=len(powers)):
        count = sum(upper)
        base = x + len(powers) - count
        for j in product(*(range(a+1) for a in powers)):
            # Repeated integration by parts on int_1^T du u^a exp(-v u).
            scale = sum((a-b)*top for a, b, top in zip(powers, j, upper))
            k = mass - len(powers) - sum(j)
            factor = s.Rational((-1)**count * prod(factorial(a)//factorial(a-b)
                                for a, b in zip(powers, j)), factorial(mass-1))
            if k > 0:
                if not count:
                    v = s.Rational(factorial(k-1), base**k)
                else:
                    i = scale-k
                    v = (0 if i < 0 else s.Rational(factorial(k-1)*(-1)**i*
                            comb(k+i-1, i)*base**i, count**(k+i)))
            else:
                h = -k
                if not count:
                    v = base**h * (s.harmonic(h) - s.log(base))
                else:
                    v = 0
                    for b in range(h+1):
                        degree = scale+b
                        poly = comb(h,b)*count**b*base**(h-b)
                        if degree == 0:
                            v += poly*(s.harmonic(h)-s.log(count)-logT)
                        else:
                            v += poly*(-1)**degree*s.Rational(base,count)**degree/degree
                v *= s.Rational((-1)**h, factorial(h))
            total += factor*v
    return s.expand_log(s.expand(total), force=True).expand()


def cube(indices, exponents, mass, cut, mark):
    if cut not in indices:
        return window(0, tuple(sorted(exponents)), mass)
    j = indices.index(cut)
    free = tuple(sorted(exponents[:j] + exponents[j+1:]))
    upper = window(1, free, mass)
    if mark is None or exponents[j]:
        return upper
    return upper-window(0, free, mass)


def groups(route):
    directions = {}
    for k, v in enumerate(route):
        unit = tuple(v)
        if next(i for i in v if i) < 0:
            unit = tuple(-i for i in v)
        directions.setdefault(unit, []).append(k)
    return list(directions.values())


@lru_cache(None)
def contract(route, cut, mark, powers):
    mass = 2 + sum(powers)
    full = numerator(route, powers, mark)
    out = []
    for outer in groups(route):
        inner = [i for i in range(len(route)) if i not in outer]
        edges = determinant(route)
        assert all(edges[tuple(sorted((i,j)))] == 1 for i in inner for j in outer)
        small = {k:v for k,v in edges.items() if all(i in inner for i in k)}
        # U = (sum inner) (sum outer) + U_inner.  In coordinates adapted
        # to the common outer momentum, U_inner/(sum inner) multiplies its
        # square in the exponential after the short Gaussian.
        kernel = full
        collected = {}
        for level in range(len(route)+1):
            add = False
            for mon, coeff in kernel.items():
                ki = tuple(mon.count(i) for i in inner)
                ko = tuple(mon.count(i) for i in outer)
                if cut in inner:
                    degree = len(outer)+sum(ko)-mass-level
                    if degree < 0:
                        continue
                    category = "inner-cut" if degree == 0 else "inner-cut-power"
                else:
                    degree = mass+level-len(inner)-sum(ki)
                    if degree < 0:
                        continue
                    category = "uncut-log" if degree == 0 else "uncut-power"
                add = True
                short = cube(inner, ki, mass+level, cut, mark)
                if category == "uncut-log":
                    # Purely singular lower counterterm: log(1/(epsilon mu^2)).
                    short = short.coeff(logT)*(logT-logLmu2)
                else:
                    # The power residue or the finite cut vertex at fixed
                    # spectator momentum. IR logarithms of K cancel between faces.
                    assert not short.expand().has(logT), (inner, mon, category, short)
                long = cube(outer, ko, mass+level, cut, mark)
                value = coeff*(-1)**level*comb(mass+level-1, level)*short*long
                k = category, degree
                collected[k] = collected.get(k,0) + value
            if not add or not small:
                break
            following = Counter()
            for a, cf in kernel.items():
                for b, v in small.items():
                    following[tuple(sorted(a+b))] += cf*v
            kernel = following
        else:
            raise ArithmeticError("Taylor degree exceeded the graph bound")
        terms = [(kind, degree, s.expand_log(s.expand(value/2**sum(powers)), force=True).expand())
                 for (kind,degree),value in sorted(collected.items())]
        out.append((tuple(inner), tuple(outer), [(a,b,v) for a,b,v in terms if v]))
    return out


def load(name):
    with gzip.open(HERE/"data"/(name+".jsonl.gz"),"rt") as fp:
        return list(map(json.loads,fp))


def write(name, rows):
    with gzip.GzipFile(str(HERE/"data"/(name+".jsonl.gz")), "wb", mtime=0) as out:
        for row in rows:
            out.write((json.dumps(row,separators=(",", ":"))+"\n").encode())


def main():
    masters = load("two_site_mellin_masters")
    table = []
    for route, cut, mark, powers, sectors in masters:
        table.append(contract(tuple(map(tuple,route)), cut, mark, tuple(powers)))
    write("two_site_one_loop_forests", ([[i,o,[[a,b,str(v)] for a,b,v in terms]]
            for i,o,terms in row] for row in table))
    print("one-loop insertions on",len(table),"Gaussian masters",flush=True)


if __name__ == "__main__":
    main()
