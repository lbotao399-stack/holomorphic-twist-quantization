#!/usr/bin/env python3
"""Exact local algebra checks for the invariant two-curvature descendants.

Run python3 stage40/closed/check_descendants.py [maximum_degree].
No numerical Lie algebra specialization and no loop amplitude is used here.
"""
from collections import defaultdict
from fractions import Fraction as Rat
from math import comb, factorial
import sys


def equal(a, b, context):
    if a != b:
        raise AssertionError((context, a, b))


def nonzero(table):
    return {k: v for k, v in table.items() if v}


def jets(a, b):
    for i in range(a + 1):
        for j in range(b + 1):
            yield (i, j), (a - i, b - j), comb(a, i) * comb(b, j)


def closure(a, b):
    """Fixed total dotted multiplicities. One column per unordered jet pair.

    Rows distinguish the ghost multi-index and two remaining curvature jets.
    For the rank lower bound use only first ghost derivatives. For the
    descendant's kernel test use *all* ghost derivatives.
    """
    weights = defaultdict(int)
    for u, v, count in jets(a, b):
        weights[tuple(sorted((u, v)))] += count
    total = defaultdict(int)
    pivots = {}
    for (u, v), multiplicity in weights.items():
        col = defaultdict(Rat)
        for left, right in ((u, v), (v, u)):
            for ghost, rest, count in jets(*left):
                if rest == right:
                    continue
                row = (ghost, min(rest, right), max(rest, right))
                sign = 1 if rest < right else -1
                total[row] += sign * count * multiplicity
                if sum(ghost) == 1:
                    col[row] += sign * count
        col = nonzero(col)
        while col:
            key = min(col)
            lead = col[key]
            if key not in pivots:
                pivots[key] = {k: x / lead for k, x in col.items()}
                break
            for k, x in pivots[key].items():
                col[k] = col.get(k, 0) - lead * x
            col = nonzero(col)
    equal(nonzero(total), {}, ("all ghost jets", a, b))
    equal(len(pivots), len(weights) - 1, ("rank", a, b))
    return len(weights)


# x = nabla_{+ dot+}, y = nabla_{+ dot-}, u and v = the two lower
# components of bar lambda. F = completed curvature, A = i lambda^ddagger-.
# E = x v - y u.  Bilinear keys V, Y, E stand for kappa(x^p F, x^q v),
# kappa(x^p y F, x^q u), kappa(x^p F, x^q E). Triple keys F, A mean
# g kappa(x^p F, [x^q (F or A), x^l u]) in structure-constant notation.
# Keep both orders of F,F until the last step.
def ordered_minus_symmetric(d):
    out = defaultdict(Rat)
    for r in range(d + 1):
        s = d - r
        w = comb(d, r)
        out["V", r + 1, s] += w
        out["Y", r, s] -= w
        out["V", r + 1, s] -= Rat(w, s + 1)
        # Subtract the two symmetric projections. An occupied y slot
        # represents x^h y x^(size-h). Move y right one x at a time
        # using y x = x y - g [F - 2 A, -], distributing every outer x.
        for slot, size, weight in (("F", r, Rat(w, r + 1)),
                                   ("u", s - 1, -Rat(w, s + 1))):
            for h in range(size + 1):
                if slot == "F":
                    out["Y", size, s] += weight
                else:
                    out["V", r + 1, size + 1] += weight
                    out["E", r + 1, size] -= weight
                for outer in range(h, size):
                    for q in range(outer + 1):
                        term = weight * comb(outer, q)
                        if slot == "F":
                            # kappa([X,F],u) = -kappa(F,[X,u]).
                            p, l = size - 1 - q, s
                        else:
                            term = -term
                            p, l = r + 1, size - 1 - q
                        out["F", p, q, l] += term
                        out["A", p, q, l] -= 2 * term
    return nonzero(out)


def vary_primitive(d):
    """Act on each connection and antifield before the physical restriction."""
    out = defaultdict(Rat)
    for i in range(d + 1):
        j = d - i
        w = comb(d, i)
        ff = w * Rat(i * j, 8) * (Rat(1, i + 2) + Rat(1, j + 2))
        fa = w * Rat(i, j + 2)
        out["E", i, j] += fa  # s_0 A = E up to rotation
        for n, m, other in ((i, j, "A"), (j, i, "F")):
            for outer in range(n):
                for l in range(outer + 1):
                    # s_0 x = -2g [u,-] up to rotation.
                    coeff = 2 * comb(outer, l)
                    out["F", m, n - 1 - l, l] += coeff * ff
                    if other == "A":
                        out["A", n - 1 - l, m, l] -= coeff * fa
                    else:
                        out["A", m, n - 1 - l, l] += coeff * fa
    return nonzero(out)


def descendants(r):
    diff = ordered_minus_symmetric(r)
    var = vary_primitive(r)
    remainder = {}
    for p in range(r + 1):
        q = r - p
        expected = comb(r, p) * Rat(p, q + 2)
        for table in (diff, var):
            equal(table.get(("E", p, q), 0), expected, ("E", r, p))
    for table in (diff, var):
        equal(set(k[0] for k in table) - {"E", "F", "A"}, set(), ("bilinear", r))
    for p in range(r):
        for q in range(r - p):
            l = r - 1 - p - q
            scale = factorial(r) // (factorial(p) * factorial(q) * factorial(l + 1))
            graph = Rat((l + 1) * (r + 2), (q + 2) * (r - p + 2))
            primitive = Rat(p * (r - p), 2) * (Rat(1, p + 2) + Rat(1, r - p + 2))
            key = ("F", p, q, l)
            equal(diff.get(key, 0), scale * graph, ("commutators", key))
            equal(graph, Rat(r - q, q + 2) - Rat(p, r - p + 2), ("telescoping", key))
            equal(var.get(key, 0), scale * primitive, ("s0", key))
            remainder[p, q, l] = diff.get(key, 0) - var.get(key, 0)
            equal(graph - primitive, Rat(4*r - p*q*(r + 4) - 4*p - 4*q,
                                         2 * (p + 2) * (q + 2)),
                  ("symmetric difference", key))
            key = ("A", p, q, l)
            equal(diff.get(key, 0), -2 * scale * graph, ("antifield", key))
            equal(diff.get(key, 0), var.get(key, 0), ("antifield cancellation", key))
    for (p, q, l), v in remainder.items():
        equal(v, remainder[q, p, l], ("colour antisymmetry", p, q, l))
    return len(remainder)


if __name__ == "__main__":
    maximum = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    if maximum < 0:
        raise ValueError("maximum degree must be nonnegative")
    blocks = columns = triples = 0
    for d in range(maximum + 1):
        for i in range(d + 1):
            columns += closure(i, d - i)
            blocks += 1
        triples += descendants(d)
    print(f"PASS degrees 0..{maximum}, {blocks} closure blocks, {columns} unordered pairs")
    print(f"PASS {triples} ordered triples, commutators, EOM, s0 primitive and antifield cancellation")
