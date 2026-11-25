"""Matrix-valued fields on momentum modes, for non-Abelian vertices.

Each mode carries a fixed elementary-matrix colour E_ij (the mode -m carries the
transpose), so that traces pick out colour-ordered components.  A CF is a list
of terms (coeff, ordered generators, colour (i,j), total momentum); products
compose colours, traces keep colour-diagonal zero-momentum terms and are
returned as polynomials of the exact engine.
"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
for sub in ("stage1", "stage2", "stage3"):
    sys.path.insert(0, os.path.join(HERE, "..", sub))
from fractions import Fraction as Fr
from superpoly import GQ, gq, Space

II = GQ(0, 1)
ZERO4 = (Fr(0),) * 4


class CF:
    def __init__(self, terms, par):
        self.t, self.par = terms, par % 2

    def __add__(s, o):
        assert s.par == o.par or not s.t or not o.t
        return CF(s.t + o.t, s.par if s.t else o.par)

    def __rmul__(s, c):
        c = gq(c)
        return CF([(c * a, g, col, m) for a, g, col, m in s.t if c * a], s.par)

    def __neg__(s):
        return (-1) * s

    def __sub__(s, o):
        return s + (-1) * o

    def __mul__(s, o):
        out = []
        for a, g1, (i, j), m1 in s.t:
            for b, g2, (k, l), m2 in o.t:
                if j != k:
                    continue
                out.append((a * b, g1 + g2, (i, l), tuple(x + y for x, y in zip(m1, m2))))
        return CF(out, s.par + o.par)

    def d(s, mu):
        return CF([(a * II * m[mu], g, col, m) for a, g, col, m in s.t if m[mu] != 0], s.par)


def comm(A, B):
    """graded commutator of matrix-valued fields"""
    sgn = -1 if (A.par and B.par) else 1
    return A * B - sgn * (B * A)


def trace(S, A):
    """Tr(A) at zero total momentum -> engine polynomial"""
    out = {}
    for a, gens, (i, j), m in A.t:
        if i != j or m != ZERO4:
            continue
        mono, sign = (), 1
        for g in gens:
            r = S.mmul(mono, (g,))
            if r is None:
                mono = None
                break
            sign *= r[0]
            mono = r[1]
        if mono is None:
            continue
        v = a * sign
        out[mono] = out[mono] + v if mono in out else v
    return S.clean(out)


class Modes:
    """a set of momentum modes with colours; fields are indexed as in stage 1"""

    def __init__(self, colour, n, par, nf):
        self.modes = list(colour.keys())
        self.colour, self.n, self.nf = colour, n, nf
        self.idx = {m: k for k, m in enumerate(self.modes)}
        neg = lambda m: tuple(-x for x in m)
        for m, (i, j) in colour.items():
            assert colour[neg(m)] == (j, i), "the mode -m must carry the transposed colour"
        allpar = []
        for _ in self.modes:
            allpar += par
        pairs = [(self.idx[m] * n + A, self.idx[neg(m)] * n + nf + A) for m in self.modes for A in range(nf)]
        self.S = Space(allpar, pairs)
        self.fpar = par

    def gen(self, A, m):
        return self.idx[m] * self.n + A

    def field(self, A):
        """the matrix-valued field with stage-1 index A (antifields: A + nf)"""
        return CF([(gq(1), (self.gen(A, m),), self.colour[m], m) for m in self.modes], self.fpar[A])

    def support(self, mono):
        """sorted tuple of mode indices of a monomial"""
        return tuple(sorted(g // self.n for g in mono))
