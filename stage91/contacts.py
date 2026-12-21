"""Ordered open one-loop cut at either endpoint or along the heat path.

Input is a polynomial J in x,y on the first slot with the second momentum
already replaced by the total minus (x,y). See stage90/COLOUR.md for the
external tensors and the common factor 1/(16*pi**2).
"""

from functools import lru_cache
from itertools import product
from math import factorial, comb, prod
import sympy as s

from graded import kernel, mu, labels
from moments90 import coordinates, moment
from opened import shifts


@lru_cache(None)
def region(powers):
    """Uniform integral where the short line has least barycentric time."""
    n, d = len(powers), sum(powers)
    # alpha_short=z, alpha_other=z+(1-(n+1)*z)*u. Integrate u, then z.
    return sum(
        s.Rational(
            factorial(d - sum(b))
            * prod(comb(a, k) * factorial(k) for a, k in zip(powers, b)),
            factorial(n + d) * (n + 1) ** (1 + d - sum(b)),
        )
        for b in product(*(range(a + 1) for a in powers))
    )


@lru_cache(None)
def difference(powers):
    if len(powers) > 1:
        return moment(powers)
    (d,) = powers
    return -s.log(2) - sum((1 - s.Rational(1, 2**k)) / k for k in range(1, d + 1))


def gaussian(polynomial, degree):
    # Each minus component must pair with a plus component. The multivariate
    # Taylor factorials cancel the permutations of identical derivatives.
    x, y, ell, m = mu
    out = s.S.Zero
    for (i, j), coefficient in s.Poly(polynomial, ell, m).terms():
        if coefficient:
            assert i + j == degree
            out += (-1) ** i * s.diff(coefficient, y, i, x, j)
    return s.expand(out)


def integrate(tags, polynomial):
    n = len(tags) - 1
    j = tags.index("R" if "R" in tags else "K")
    degree = n - (1 if "R" in tags or "B" in tags else 2)
    F = gaussian(polynomial, degree)
    if not F:
        return s.S.Zero
    axes, place = coordinates(shifts(n), j)
    F = F.xreplace(place)
    if "B" in tags:
        k = tags.index("B")
        F *= axes[k - int(k > j)]
    rule = region if "R" in tags else difference
    return s.expand(
        sum(v * rule(tuple(sorted(p))) for p, v in s.Poly(F, *axes).terms())
    )


def response(pair, backgrounds, J=1, *, form=True, leg=0):
    """Positive generator U (form=True) or ordinary contact. No spectator signs."""
    if leg not in (0, 1) or len(pair) != 2 or not all(x in labels for x in pair):
        raise ValueError((pair, leg))
    row = kernel(leg, form).get((pair, backgrounds), {})
    return s.expand(sum(integrate(tags, value * J) for tags, value in row.items()))


def jet(pair, left=(), right=(), *, form=True, leg=0):
    for incoming, w in kernel(leg, form):
        if incoming != pair:
            continue
        end = shifts(len(w))[-1]
        J = s.prod(mu[d] for d in left) * s.prod(end[d] - mu[d] for d in right)
        value = response(pair, w, J, form=form, leg=leg)
        if value:
            yield w, value
