#!/usr/bin/env python3
r"""Stage 36 / ch6_0_3 -- exact proper-time integrals of one-loop triangles with one subtracted cut.

Routing (own, independent of the article's): lines k1 = q (O -> V1), k2 = q + p1 (V1 -> V2), k3 = q + p1 + p2
(V2 -> O); the output letters at V1, V2 carry incoming momenta p1, p2.  With D(k) = int_eps^L e^{-tau k^2} on uncut
lines and Kcheck(k) = [e^{-tau k^2}]_{tau=0}^{tau=eps} on the cut line m:

  sum tau_i k_i^2 = T (q - q0)^2 + T delta,   q0 = -(x2 p1 + x3 (p1+p2)),
  delta = x2 p1^2 + x3 (p1+p2)^2 - (x2 p1 + x3 (p1+p2))^2,   x_i = tau_i / T,
  int d^4q/(2 pi)^4 e^{-T q'^2} q'^beta = (16 pi^2 T^2)^{-1} prod_mu [(beta_mu - 1)!! / (2T)^{beta_mu/2}].

Units: every integral below is in units of 1/(16 pi^2).  For a numerator monomial q^alpha:
  I^{(r)}_m[q^alpha] = sum_beta C(alpha,beta) m(beta) q0^{alpha-beta} (-delta)^{s-r}/(s-r)! integrated with
  J^{(r)}_m(j,k) = int_{[1,oo)^2} du dv { [tau2^j tau3^k T^{-(j+k+2+r)}]_{tau_m = 1} - [ . ]_{tau_m = 0} }
  (r = 0: finite part, r = 1: coefficient of 1/eps, r = 2: of 1/eps^2; tau_a, tau_b = u, v on the uncut lines).
Uncut triangle: coefficient of log(L/eps) = same with r = 1 and int_{R1} x2^j x3^k = j! k!/(j+k+2)!.
Logarithms are kept as symbols log2, log3 (log(3/2) = log3 - log2).
"""
import json, itertools
from math import comb, factorial
from fractions import Fraction as Fr
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
CACHE = HERE / "out" / "integral_cache.json"
u = sp.Symbol("u", positive=True)
LOG2, LOG3 = sp.log(2), sp.log(3)


def _F_inner(b, M, a):
    """int_1^oo v^b (a + v)^{-M} dv  (requires b <= M-2)"""
    assert b <= M - 2, (b, M)
    tot = sp.Integer(0)
    for l in range(b + 1):
        tot += sp.binomial(b, l) * (-a) ** (b - l) * (a + 1) ** (l - M + 1) / (M - l - 1)
    return tot


def _int_1_oo(G):
    """exact int_1^oo G(u) du for a rational G that is integrable at infinity"""
    G = sp.apart(sp.together(G), u)
    terms = sp.Add.make_args(G)
    res = sp.Integer(0)
    logsum = {}
    for t in terms:
        if t == 0:
            continue
        num, den = sp.fraction(sp.factor(t))
        # den = c * (u + r)^n
        if den.is_number:
            raise ValueError(f"polynomial part {t} does not integrate")
        pd = sp.Poly(den, u)
        roots = sp.roots(pd)
        assert len(roots) == 1, t
        (rt, n), = roots.items()
        r = -rt
        c = sp.simplify(t * (u + r) ** n)
        assert c.free_symbols == set(), (t, c)
        if n == 1:
            logsum[r] = logsum.get(r, 0) + c
        else:
            res += c * sp.Integer(1 + r) ** (1 - n) / (n - 1)
    tot = sum(logsum.values())
    assert sp.simplify(tot) == 0, ("log divergence", logsum)
    for r, c in logsum.items():
        res += -c * sp.log(1 + r)
    return sp.nsimplify(sp.expand(sp.expand_log(res, force=True)), [LOG2, LOG3]) if False else \
        sp.expand(sp.expand_log(res, force=True))


_J = {}


def J(m, j, k, r):
    """J^{(r)}_m(j,k) as (rational, log2, log3) Fractions"""
    key = (m, j, k, r)
    if key in _J:
        return _J[key]
    M = j + k + 2 + r
    if m == 1:
        a, b, sub = j, k, True
    elif m == 2:
        a, b, sub = 0, k, j == 0
    else:
        a, b, sub = 0, j, k == 0
    G = u ** a * _F_inner(b, M, 1 + u)
    if sub:
        G -= u ** a * _F_inner(b, M, u)
    val = _int_1_oo(G)
    l2 = val.coeff(LOG2)
    l3 = val.coeff(LOG3)
    rat = sp.expand(val - l2 * LOG2 - l3 * LOG3)
    assert rat.is_Rational and sp.sympify(l2).is_Rational and sp.sympify(l3).is_Rational, (key, val)
    out = (Fr(int(rat.p), int(rat.q)), Fr(int(sp.Rational(l2).p), int(sp.Rational(l2).q)),
           Fr(int(sp.Rational(l3).p), int(sp.Rational(l3).q)))
    _J[key] = out
    return out


def dirichlet(j, k):
    return Fr(factorial(j) * factorial(k), factorial(j + k + 2))


# ----------------------------------------------------------------------------------------------------------------
# q-monomial tables
# ----------------------------------------------------------------------------------------------------------------
X2, X3 = sp.symbols("x2 x3")
P1 = sp.symbols("p1_0:4")
P2 = sp.symbols("p2_0:4")
PGENS = list(P1) + list(P2)
Q0 = [-(X2 * P1[mu] + X3 * (P1[mu] + P2[mu])) for mu in range(4)]
DELTA = sp.expand(X2 * sum(P1[mu] ** 2 for mu in range(4))
                  + X3 * sum((P1[mu] + P2[mu]) ** 2 for mu in range(4))
                  - sum((X2 * P1[mu] + X3 * (P1[mu] + P2[mu])) ** 2 for mu in range(4)))


def _dfact(n):
    return 1 if n <= 0 else n * _dfact(n - 2)


def _xpoly_terms(alpha, r):
    """sum_beta ... as a sympy Poly in (x2, x3, p's) for given r"""
    tot = sp.Integer(0)
    for beta in itertools.product(*[range(0, a + 1, 2) for a in alpha]):
        s = sum(beta) // 2
        if s < r:
            continue
        coef = sp.Integer(1)
        for a, b in zip(alpha, beta):
            coef *= sp.binomial(a, b) * sp.Rational(_dfact(b - 1), 2 ** (b // 2))
        mono = sp.Integer(1)
        for mu in range(4):
            mono *= Q0[mu] ** (alpha[mu] - beta[mu])
        n = s - r
        tot += coef * mono * (-DELTA) ** n / sp.factorial(n)
    return sp.Poly(sp.expand(tot), X2, X3, *PGENS)


_TABLE = None


def _load():
    global _TABLE
    if _TABLE is None:
        _TABLE = json.loads(CACHE.read_text()) if CACHE.exists() else {}
    return _TABLE


def save():
    if _TABLE is not None:
        CACHE.parent.mkdir(exist_ok=True)
        CACHE.write_text(json.dumps(_TABLE))


def _enc(fr3):
    return [f"{x.numerator}/{x.denominator}" for x in fr3]


def table_entry(alpha, kind):
    """kind in ('fin1','fin2','fin3','div1_1',..., 'div2_m', 'log'): returns dict pexp(tuple of 8) -> (r, l2, l3)"""
    T = _load()
    key = f"{kind}:{','.join(map(str, alpha))}"
    if key in T:
        return {tuple(map(int, e.split(','))): tuple(Fr(x) for x in v) for e, v in T[key].items()}
    if kind == "log":
        P = _xpoly_terms(alpha, 1)
        res = {}
        for mon, c in P.terms():
            j, k = mon[0], mon[1]
            pe = tuple(mon[2:])
            v = Fr(int(sp.Rational(c).p), int(sp.Rational(c).q)) * dirichlet(j, k)
            res[pe] = (res.get(pe, (Fr(0), Fr(0), Fr(0)))[0] + v, Fr(0), Fr(0))
    else:
        r = 0 if kind.startswith("fin") else int(kind[3])
        m = int(kind[-1])
        P = _xpoly_terms(alpha, r)
        res = {}
        for mon, c in P.terms():
            j, k = mon[0], mon[1]
            pe = tuple(mon[2:])
            cc = Fr(int(sp.Rational(c).p), int(sp.Rational(c).q))
            jv = J(m, j, k, r)
            old = res.get(pe, (Fr(0), Fr(0), Fr(0)))
            res[pe] = tuple(o + cc * x for o, x in zip(old, jv))
        res = {e: v for e, v in res.items() if any(v)}
    T[key] = {",".join(map(str, e)): _enc(v) for e, v in res.items()}
    return res


if __name__ == "__main__":
    # the three master integrals of the article (eq:three-master-uv-ints) in this normalisation:
    # m = 1 cut, J^{(0)}_1 with (j,k) mapping tau2 = u, tau3 = v
    print("int 1/(1+u+v)^3        =", J(2, 1, 0, 0), "(expect 1/6)")       # tau2 = 1 cut, tau1^0 tau3^0 / T^3 with j=1
    print("int (1+u+v)^-2-(u+v)^-2 =", J(1, 0, 0, 0), "(expect -log(3/2))")
    print("int v[(1+u+v)^-3-(u+v)^-3] =", J(1, 0, 1, 0), "(expect -1/2 log(3/2) - 1/12)")
