#!/usr/bin/env python3
r"""Stage 36 / ch6_0_3 -- independent one-loop engine in the article's Chapter 5 conventions (C135).

Core algebra:
  * Q2: exact numbers a + b i + c sqrt2 + d i sqrt2 (a..d rational);
  * Poly: polynomials in the 4-vector components of the loop momentum q and the external momenta p1, p2
    (variables 0..11) and one homotopy parameter s (variable 12);
  * the Euclidean sigma matrices, epsilon tensors and S_L of Appendix A (eq:clifford-plus, eq:z-coords);
  * the kinematic letter alphabet (fields and antifields, colour stripped) with parity, field/antifield type,
    colour kind ('adj', 'R' = upper matter index, 'Rb' = lower matter index) and canonical conjugate.

Conventions (read off Appendix A and Def. 5.1 of article_current/sec3_action_gauges.tex):
  * Fourier Phi(x) = int e^{i k.x} Phi(k): d_mu -> i k_mu on a letter of incoming momentum k;
    bispinor d_{a adot} = sigma^mu_{a adot} d_mu -> k_{a adot} := i sigma^mu_{a adot} k_mu;
  * eps^{+-} = +1 = -eps_{+-} (same for dotted), psi^a = eps^{ab} psi_b, psi_b = eps_{bc} psi^c;
  * sigma^mu_{a bdot} = (-i 1, s1, s2, s3), sigmabar^{mu adot b} = eps^{adot cdot} eps^{bd} sigma^mu_{d cdot};
  * antibracket {phi^dd, phi} = +1, {phi, phi^dd} = -1 for every parity (Appendix A: {V^dd, V} = +delta),
    {A,B} = (d_r A/d phi^dd)(d_l B/d phi) - (d_r A/d phi)(d_l B/d phi^dd), s O = {S, O}.
Spinor index values: undotted 0 = '+', 1 = '-'; dotted 0 = '+dot', 1 = '-dot'.
"""
from fractions import Fraction as Fr
import itertools

# ----------------------------------------------------------------------------------------------------------------
# exact numbers in Q(i, sqrt2)
# ----------------------------------------------------------------------------------------------------------------
class Q2:
    __slots__ = ("a", "b", "c", "d")          # a + b i + c r + d i r,  r = sqrt2

    def __init__(self, a=0, b=0, c=0, d=0):
        self.a, self.b, self.c, self.d = Fr(a), Fr(b), Fr(c), Fr(d)

    @staticmethod
    def i():
        return Q2(0, 1)

    @staticmethod
    def r2():
        return Q2(0, 0, 1)

    def __add__(self, o):
        if not isinstance(o, Q2):
            o = Q2(o)
        return Q2(self.a + o.a, self.b + o.b, self.c + o.c, self.d + o.d)

    __radd__ = __add__

    def __neg__(self):
        return Q2(-self.a, -self.b, -self.c, -self.d)

    def __sub__(self, o):
        return self + (-o if isinstance(o, Q2) else Q2(-Fr(o)))

    def __mul__(self, o):
        if not isinstance(o, Q2):
            o = Fr(o)
            return Q2(self.a * o, self.b * o, self.c * o, self.d * o)
        a1, b1, c1, d1 = self.a, self.b, self.c, self.d
        a2, b2, c2, d2 = o.a, o.b, o.c, o.d
        # (x1 + y1 r)(x2 + y2 r) with x = a + b i, y = c + d i, r^2 = 2
        # x1 x2 + 2 y1 y2 + (x1 y2 + y1 x2) r
        xr = a1 * a2 - b1 * b2 + 2 * (c1 * c2 - d1 * d2)
        xi = a1 * b2 + b1 * a2 + 2 * (c1 * d2 + d1 * c2)
        yr = a1 * c2 - b1 * d2 + c1 * a2 - d1 * b2
        yi = a1 * d2 + b1 * c2 + c1 * b2 + d1 * a2
        return Q2(xr, xi, yr, yi)

    __rmul__ = __mul__

    def conj_sqrt2(self):
        return Q2(self.a, self.b, -self.c, -self.d)

    def inv(self):
        # 1/(x + y r) = (x - y r)/(x^2 - 2 y^2); x, y Gaussian rationals
        x = (self.a, self.b)
        y = (self.c, self.d)
        x2 = (x[0] * x[0] - x[1] * x[1], 2 * x[0] * x[1])
        y2 = (y[0] * y[0] - y[1] * y[1], 2 * y[0] * y[1])
        n = (x2[0] - 2 * y2[0], x2[1] - 2 * y2[1])          # Gaussian rational
        nn = n[0] * n[0] + n[1] * n[1]
        ninv = (n[0] / nn, -n[1] / nn)
        num = self.conj_sqrt2()
        return num * Q2(ninv[0], ninv[1])

    def __truediv__(self, o):
        if not isinstance(o, Q2):
            return self * Fr(1, 1) * (1 / Fr(o))
        return self * o.inv()

    def iszero(self):
        return self.a == 0 and self.b == 0 and self.c == 0 and self.d == 0

    def __eq__(self, o):
        if not isinstance(o, Q2):
            o = Q2(o)
        return (self - o).iszero()

    def __hash__(self):
        return hash((self.a, self.b, self.c, self.d))

    def __repr__(self):
        return f"Q2({self.a},{self.b},{self.c},{self.d})"

    def sym(self):
        import sympy as sp
        r = sp.sqrt(2)
        R = lambda f: sp.Rational(f.numerator, f.denominator)
        return R(self.a) + sp.I * R(self.b) + r * R(self.c) + sp.I * r * R(self.d)

    def __str__(self):
        return str(self.sym())


ZERO = Q2()
ONE = Q2(1)
I_ = Q2(0, 1)
R2 = Q2(0, 0, 1)
IR2 = Q2(0, 0, 0, 1)


def q2(x):
    return x if isinstance(x, Q2) else Q2(x)


# ----------------------------------------------------------------------------------------------------------------
# polynomials: q_mu (0..3), p1_mu (4..7), p2_mu (8..11), s (12)
# ----------------------------------------------------------------------------------------------------------------
NV = 13
Z13 = (0,) * NV


class Poly(dict):
    """dict exponent-tuple -> Q2"""

    @staticmethod
    def const(c):
        P = Poly()
        c = q2(c)
        if not c.iszero():
            P[Z13] = c
        return P

    @staticmethod
    def var(i, c=1):
        e = [0] * NV
        e[i] = 1
        P = Poly()
        P[tuple(e)] = q2(c)
        return P

    def copy(self):
        P = Poly()
        P.update(self)
        return P

    def __add__(self, o):
        P = self.copy()
        for e, c in o.items():
            v = P.get(e)
            v = c if v is None else v + c
            if v.iszero():
                P.pop(e, None)
            else:
                P[e] = v
        return P

    def __neg__(self):
        P = Poly()
        for e, c in self.items():
            P[e] = -c
        return P

    def __sub__(self, o):
        return self + (-o)

    def scale(self, c):
        c = q2(c)
        if c.iszero():
            return Poly()
        P = Poly()
        for e, v in self.items():
            P[e] = v * c
        return P

    def __mul__(self, o):
        if not isinstance(o, Poly):
            return self.scale(o)
        P = Poly()
        for e1, c1 in self.items():
            for e2, c2 in o.items():
                e = tuple(x + y for x, y in zip(e1, e2))
                v = c1 * c2
                w = P.get(e)
                v = v if w is None else w + v
                if v.iszero():
                    P.pop(e, None)
                else:
                    P[e] = v
        return P

    def iszero(self):
        return len(self) == 0

    def degree_in(self, idx):
        return max((sum(e[i] for i in idx) for e in self), default=-1)


def lin(coeffs):
    """linear polynomial sum_i coeffs[i] * var_i (coeffs: dict index -> number)"""
    P = Poly()
    for i, c in coeffs.items():
        c = q2(c)
        if not c.iszero():
            e = [0] * NV
            e[i] = 1
            P[tuple(e)] = c
    return P


# ----------------------------------------------------------------------------------------------------------------
# spinor and vector conventions (Appendix A)
# ----------------------------------------------------------------------------------------------------------------
# sigma^mu_{a bdot}: (-i 1, sigma1, sigma2, sigma3), rows a = (+,-), columns bdot = (+dot,-dot)
SIG = [
    [[-I_, ZERO], [ZERO, -I_]],
    [[ZERO, ONE], [ONE, ZERO]],
    [[ZERO, -I_], [I_, ZERO]],
    [[ONE, ZERO], [ZERO, -ONE]],
]
EPS_UP = [[ZERO, ONE], [-ONE, ZERO]]        # eps^{+-} = +1
EPS_DN = [[ZERO, -ONE], [ONE, ZERO]]        # eps_{+-} = -1


def sigbar(mu, adot, b):
    """sigmabar^{mu adot b} = eps^{adot cdot} eps^{b d} sigma^mu_{d cdot}"""
    tot = ZERO
    for cd in range(2):
        for d in range(2):
            tot = tot + EPS_UP[adot][cd] * EPS_UP[b][d] * SIG[mu][d][cd]
    return tot


SIGBAR = [[[sigbar(mu, ad, b) for b in range(2)] for ad in range(2)] for mu in range(4)]


def SL(mu, nu, a, b):
    """(S_L^{mu nu})_a^b = i/4 (sigma^mu_{a cdot} sigmabar^{nu cdot b} - (mu<->nu))"""
    tot = ZERO
    for cd in range(2):
        tot = tot + SIG[mu][a][cd] * SIGBAR[nu][cd][b] - SIG[nu][a][cd] * SIGBAR[mu][cd][b]
    return tot * Q2(0, Fr(1, 4))


def check_clifford():
    """eq:clifford-plus: sigma^mu sigmabar^nu + sigma^nu sigmabar^mu = -2 delta^{mu nu} 1"""
    for mu in range(4):
        for nu in range(4):
            for a in range(2):
                for b in range(2):
                    tot = ZERO
                    for cd in range(2):
                        tot = tot + SIG[mu][a][cd] * SIGBAR[nu][cd][b] + SIG[nu][a][cd] * SIGBAR[mu][cd][b]
                    want = Q2(-2) if (mu == nu and a == b) else ZERO
                    assert tot == want, (mu, nu, a, b, tot)
    return True


# momentum variable blocks
QV = [0, 1, 2, 3]
P1V = [4, 5, 6, 7]
P2V = [8, 9, 10, 11]
SVAR = 12


def vec_poly(block, coeff=1):
    """the 4-vector (block_0..3) as list of linear polys"""
    return [Poly.var(block[mu], coeff) for mu in range(4)]


def bispinor(vec4, a, ad):
    """k_{a adot} = i sigma^mu_{a adot} k_mu  (vec4: list of 4 polys)"""
    tot = Poly()
    for mu in range(4):
        c = I_ * SIG[mu][a][ad]
        if not c.iszero():
            tot = tot + vec4[mu].scale(c)
    return tot


def raise_dot(comp_lower):
    """v^{adot} = eps^{adot bdot} v_{bdot}; comp_lower: list over bdot of objects supporting scale/+"""
    out = []
    for ad in range(2):
        tot = None
        for bd in range(2):
            e = EPS_UP[ad][bd]
            if e.iszero():
                continue
            term = comp_lower[bd].scale(e)
            tot = term if tot is None else tot + term
        out.append(tot)
    return out


# ----------------------------------------------------------------------------------------------------------------
# letters (colour stripped). Spinor components: fields carry LOWER indices, antifields UPPER indices.
# ----------------------------------------------------------------------------------------------------------------
LETTERS = {}


def _reg(name, parity, kind, field, conj):
    LETTERS[name] = dict(parity=parity, kind=kind, field=field, conj=conj)


def _pair(fname, fpar, kind_f, aname, kind_a):
    _reg(fname, fpar, kind_f, True, aname)
    _reg(aname, 1 - fpar, kind_a, False, fname)


for mu in range(4):
    _pair(f"V{mu}", 0, "adj", f"V{mu}d", "adj")                 # V_mu,  V^{mu dd}
for a, s in ((0, "+"), (1, "-")):
    _pair(f"lam{s}", 1, "adj", f"lam{s}d", "adj")               # lambda_a, lambda^{dd a}
    _pair(f"lb{s}", 1, "adj", f"lb{s}d", "adj")                 # lambdabar_adot, lambdabar^{dd adot}
    _pair(f"psi{s}", 1, "R", f"psi{s}d", "Rb")                  # psi_a^I, psi^{dd a}_I
    _pair(f"psib{s}", 1, "Rb", f"psib{s}d", "R")                # psibar_{adot I}, psibar^{dd adot I}
_pair("D", 0, "adj", "Dd", "adj")
_pair("c", 1, "adj", "cd", "adj")
_pair("cp", 1, "adj", "cpd", "adj")                             # c'_A, c'^{dd A}
_pair("Bp", 0, "adj", "Bpd", "adj")
_pair("phi", 0, "R", "phid", "Rb")
_pair("F", 0, "R", "Fd", "Rb")
_pair("phib", 0, "Rb", "phibd", "R")
_pair("Fb", 0, "Rb", "Fbd", "R")

SPIN = ("+", "-")


def par(n):
    return LETTERS[n]["parity"]


def conj(n):
    return LETTERS[n]["conj"]


def isfield(n):
    return LETTERS[n]["field"]


def omega(u, v):
    """antibracket of coordinate letters {u, v} (number), colour/momentum delta stripped"""
    if conj(u) != v:
        return ZERO
    return ONE if not isfield(u) else -ONE        # {phi^dd, phi} = +1, {phi, phi^dd} = -1


# ----------------------------------------------------------------------------------------------------------------
# linear combinations of letters with momentum-polynomial coefficients ("LC": dict letter -> Poly in a 4-vector)
# Operators on letters are stored as functions  op(letter, kvec) -> LC, kvec = list of 4 Polys (the letter's
# incoming momentum); d_mu -> i k_mu.
# ----------------------------------------------------------------------------------------------------------------
def lc_add(A, B, c=1):
    out = {k: v.copy() for k, v in A.items()}
    for k, v in B.items():
        w = v.scale(c)
        out[k] = out[k] + w if k in out else w
        if out[k].iszero():
            del out[k]
    return out


def lc_scale(A, c):
    out = {}
    for k, v in A.items():
        w = v.scale(c) if not isinstance(c, Poly) else v * c
        if not w.iszero():
            out[k] = w
    return out


def lc_term(letter, coeff):
    if isinstance(coeff, Poly):
        return {} if coeff.iszero() else {letter: coeff}
    c = q2(coeff)
    return {} if c.iszero() else {letter: Poly.const(c)}


def ksq(k):
    """k^2 = sum_mu k_mu k_mu"""
    tot = Poly()
    for mu in range(4):
        tot = tot + k[mu] * k[mu]
    return tot


def dmu(k, mu):
    """d_mu -> i k_mu"""
    return k[mu].scale(I_)


def dbis(k, a, ad):
    """d_{a adot} -> k_{a adot} = i sigma^mu k_mu"""
    return bispinor(k, a, ad)


def dbis_up(k, a, ad):
    """d_a^{adot} = eps^{adot bdot} d_{a bdot}"""
    tot = Poly()
    for bd in range(2):
        e = EPS_UP[ad][bd]
        if not e.iszero():
            tot = tot + dbis(k, a, bd).scale(e)
    return tot
