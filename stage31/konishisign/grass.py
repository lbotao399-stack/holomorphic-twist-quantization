"""Minimal exact Grassmann algebra (sympy coefficients) and the article's two-component spinor conventions.

All generators are odd.  An element is a dict {sorted tuple of generator ids: sympy coefficient}.  Even objects
(bosonic fields, momenta, couplings) live in the coefficients.  Conventions are those of
article_rewrite/appendix_a_conventions.tex (spinor index order (+,-) <-> (0,1)).
"""
import sympy as sp

I, SQ2 = sp.I, sp.sqrt(2)

# ---------------------------------------------------------------- spinor conventions (Appendix A)
# eps^{+-} = +1 = -eps_{+-};  eps^{-+} = -1 = -eps_{-+}  (same for dotted)
EPS_UP = sp.Matrix([[0, 1], [-1, 0]])      # eps^{ab}
EPS_DN = sp.Matrix([[0, -1], [1, 0]])      # eps_{ab}
PAULI = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -I], [I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
SIG = [-I * sp.eye(2)] + PAULI                                  # (sigma^mu)_{a bdot}, rows a, cols bdot
# (sigmabar^mu)^{adot b} := eps^{adot cdot} eps^{b d} (sigma^mu)_{d cdot}
SIGB = [sp.Matrix(2, 2, lambda ad, b: sum(EPS_UP[ad, cd] * EPS_UP[b, d] * SIG[m][d, cd]
                                          for cd in range(2) for d in range(2))) for m in range(4)]
P, M = 0, 1                                                      # spinor index values '+', '-'


class G:
    """Element of a Grassmann algebra; generators are integers ordered by value."""
    def __init__(self, terms=None):
        self.t = {k: v for k, v in (terms or {}).items() if v != 0}

    @staticmethod
    def gen(i):
        return G({(i,): sp.Integer(1)})

    @staticmethod
    def num(c):
        return G({(): sp.sympify(c)})

    def __add__(s, o):
        o = o if isinstance(o, G) else G.num(o)
        r = dict(s.t)
        for k, v in o.t.items():
            r[k] = sp.expand(r.get(k, 0) + v)
        return G(r)

    __radd__ = __add__

    def __neg__(s):
        return G({k: -v for k, v in s.t.items()})

    def __sub__(s, o):
        return s + (-(o if isinstance(o, G) else G.num(o)))

    def __mul__(s, o):
        if not isinstance(o, G):
            return G({k: sp.expand(v * o) for k, v in s.t.items()})
        r = {}
        for k1, v1 in s.t.items():
            for k2, v2 in o.t.items():
                if set(k1) & set(k2):
                    continue
                seq = list(k1 + k2)
                sign = 1
                for i in range(len(seq)):                 # bubble sort, count transpositions
                    for j in range(len(seq) - 1 - i):
                        if seq[j] > seq[j + 1]:
                            seq[j], seq[j + 1] = seq[j + 1], seq[j]
                            sign = -sign
                key = tuple(seq)
                r[key] = sp.expand(r.get(key, 0) + sign * v1 * v2)
        return G(r)

    def __rmul__(s, c):
        return G({k: sp.expand(c * v) for k, v in s.t.items()})

    def dl(s, i):
        """left derivative d/d(gen i)"""
        r = {}
        for k, v in s.t.items():
            if i in k:
                p = k.index(i)
                key = k[:p] + k[p + 1:]
                r[key] = sp.expand(r.get(key, 0) + (-1) ** p * v)
        return G(r)

    def apply(s, f):
        return G({k: sp.expand(f(v)) for k, v in s.t.items()})

    def is_zero(s):
        return all(sp.simplify(v) == 0 for v in s.t.values())

    def coeff(s, key):
        return sp.simplify(s.t.get(tuple(key), 0))

    def __repr__(s):
        return " + ".join(f"({sp.simplify(v)})*{k}" for k, v in s.t.items()) or "0"


def gsum(items):
    out = G()
    for x in items:
        out = out + x
    return out
