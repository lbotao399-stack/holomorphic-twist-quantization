"""Fourier symbols on Stage 59 words in the ordinary matched source prescription.

W and Wbar are coefficients of ordinary monomials indexed by sorted tuples.
A source letter is ('gamma' or 'beta', component, jet1, jet2); beta means
the physical psi_+ here. Select an ordered subword by positions, not species.
For T, multiply by i**jets/(16*pi**2)**n. For the physical charge there is
an additional -i*sqrt(2). The output key consists of:
  (spectators, unbarred scalars at P, plus fermion at P, minus fermion at P
   or None, barred scalars at Q, number of input derivatives, kernel key).
Put the P-block, then the Q-block, then the spectators. Derivative symbols
act on the entire indicated block. Fermions at P are in plus, minus order.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import factorial, prod

from kernel import kernel


def derivative(poly, indices):
    for monomial, c in poly.items():
        rest = list(monomial)
        for i in indices:
            if i not in rest:
                break
            c *= rest.count(i)
            rest.remove(i)
        else:
            yield tuple(rest), c


def tensors(W, Wbar, inputs, J, h, charge):
    for bars, y in derivative(Wbar, (J,)):
        for M in sorted(set(combinations(bars, h))):
            weight = prod(factorial(c) for c in Counter(M).values())
            for b, u in derivative({bars: y}, M):
                for fields, z in derivative(W, inputs + M):
                    for K in sorted(set(fields)):
                        for f, v in derivative({fields: z}, (K,)):
                            if not charge:
                                yield f, K, None, b, u * v * F(1, weight)
                                continue
                            for L in sorted(set(f)):
                                for g, t in derivative({f: v}, (L,)):
                                    yield g, K, L, b, u * t * F(1, weight)


def act(n, word, W, Wbar, *, charge=False):
    if n < 1:
        raise ValueError("positive loop order required")
    if any(x[0] not in ("gamma", "beta") for x in word):
        raise ValueError("ungauged bottom letters only")
    for poly in (W, Wbar):
        if any(tuple(sorted(z)) != z for z in poly):
            raise ValueError("sort the indices of each ordinary monomial")
    out = defaultdict(lambda: 0)
    scalar = [i for i, x in enumerate(word) if x[0] == "gamma"]
    fermion = [i for i, x in enumerate(word) if x[0] == "beta"]
    for pos, j in enumerate(fermion):
        sign = (-1) ** pos
        f = word[j][2:]
        for m in range(1, min(len(scalar), n) + 1):
            h = n + 1 - m
            for chosen in combinations(scalar, m):
                tail = tuple(
                    x for i, x in enumerate(word) if i != j and i not in chosen
                )
                I = tuple(word[i][1] for i in chosen)
                s = tuple(word[i][2:] for i in chosen)
                d = sum(f) + sum(map(sum, s))
                symbol = None
                for phi, K, L, bar, c in tensors(W, Wbar, I, word[j][1], h, charge):
                    if symbol is None:
                        symbol = kernel(s, f, h)
                    for powers, coeff in symbol.items():
                        if not bar:
                            a, b, r, p1, p2, q1, q2 = powers
                            if b or q1 or q2:
                                continue
                            powers = (a + r, 0, 0, p1, p2, 0, 0)
                        out[tail, phi, K, L, bar, d, powers] += sign * c * coeff
    return {key: v for key, v in out.items() if v != 0}
