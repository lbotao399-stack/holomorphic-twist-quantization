#!/usr/bin/env python3
"""Stage 26: symbolic post-processing of the Feynman-parameter results.

For every (colour key, signature) the stored arrays are restricted to the BPS sector (external lambdabar components,
V_{+a} legs, holomorphic momenta h_0 = b, h_1 = c), the generating variables are restored
    genE -> [1, al1, al2, be1, be2],   genL monomial in z_{s,a} -> prod w_s (al or be)_a,
and the generating factor exp(i sum_s w_s v_s.Q_s(x)) is attached, Q_s(x) = P_s - sk_s sum_i x_i sk_i P_i.
Two evaluations:
  taylor(N): exact class of every derivative pattern with |I| + |J| <= N (Dirichlet integrals of monomials);
  nodes():   the Feynman integrand as sum over terms  poly(x, s) * exp(sum_i x_i L_i(s))  for the exact (all-order)
             Hermite-Genocchi evaluation.
"""
import itertools, pickle, sys
from math import factorial
from pathlib import Path
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "stage25"))
import analyze as AN

OUT = HERE / "out"
al = sp.symbols("al1 al2")
be = sp.symbols("be1 be2")
xs = sp.symbols("x1:5")
s_ = sp.Symbol("s")
GEN_E = [sp.Integer(1), al[0], al[1], be[0], be[1]]
PSI_LEG = sp.symbols("psiA psiB")
H = [AN.bp, AN.cp]


def load(X, Y, ch):
    return pickle.load(open(OUT / f"fp_{X}_{Y}_{ch}.pkl", "rb"))


def _real(x):
    from fractions import Fraction
    if abs(x) < 1e-13:
        return sp.Integer(0)
    for basis, val in ((sp.Integer(1), 1.0), (sp.sqrt(2), 2 ** 0.5)):
        f = Fraction(x / val).limit_denominator(2000)
        if abs(float(f) * val - x) < 1e-10:
            return sp.Rational(f.numerator, f.denominator) * basis
    f = Fraction(x).limit_denominator(100000)
    assert abs(float(f) - x) < 1e-9, x
    return sp.Rational(f.numerator, f.denominator)


def q(z):
    z = complex(z)
    return _real(z.real) + sp.I * _real(z.imag)


def pol_vectors(ext):
    out = []
    for j, (f, _, _) in enumerate(ext):
        if f == "L":
            lb = AN.lb0 if j == 0 else AN.lb1
            out.append({2: lb[0], 3: lb[1]})
        elif f == "V":
            Vp = AN.V0 if j == 0 else AN.V1
            out.append({mu: sum(q(AN.MH[mu, a]) * Vp[a] for a in range(2)) for mu in range(4)})
        elif f == "LP":
            out.append({0: PSI_LEG[j]})            # psi_+ component (psi_- = 0 on shell for holomorphic p)
        else:
            out.append(None)
    return out


def mom_monomial(eexp, NE):
    m = sp.Integer(1)
    for j in range(NE):
        for mu in range(4):
            k = eexp[4 * j + mu]
            if k:
                m *= sum(q(AN.MH[mu, a]) * H[j][a] for a in range(2)) ** k
    return sp.expand(m)


def dot(v, coefs):
    """v.Q for Q = sum_j coefs_j e_j:  sum_j coefs_j (v_1 h_j1 + v_2 h_j2)"""
    return sum(c * (v[0] * H[j][0] + v[1] * H[j][1]) for j, c in enumerate(coefs) if c)


def exponent(sig):
    """sum_i x_i L_i (homogeneous in x, using sum x = 1), and the per-slot (letter, weight) data"""
    n, lines, slots = sig
    tot = 0
    for (letter, w, sk, P) in slots:
        if letter is None:
            continue
        v = al if letter == "X" else be
        wv = sp.Integer(1) if w == "1" else s_
        for i in range(n):
            ski, Pi = lines[i]
            Qi = [P[j] - sk * ski * Pi[j] for j in range(len(P))]       # Q_s at the vertex x = e_i
            tot += xs[i] * wv * dot(v, Qi)
    return sp.expand(sp.I * tot)


def genL_values(sig, mons):
    n, lines, slots = sig
    z = []
    for si in range(3):
        for a in range(2):
            if si < len(slots) and slots[si][0] is not None:
                letter, w = slots[si][0], slots[si][1]
                v = al if letter == "X" else be
                z.append((sp.Integer(1) if w == "1" else s_) * v[a])
            else:
                z.append(sp.Integer(0))
    vals = []
    for mon in mons:
        t = sp.Integer(1)
        for u in mon:
            t *= z[u]
        vals.append(t)
    return vals


def prefactors(data, parts=None, npow=1):
    """{(ck, sig): sympy polynomial in x, s, al, be, momenta, polarizations} for the finite part (-2 R_1) or the pole"""
    ext = data["externals"]
    NE = len(ext)
    pols = pol_vectors(ext)
    mons = data["mons"]
    out = {}
    for part, res in data["results"].items():
        if parts is not None and part not in parts:
            continue
        for (ck, sig), d in res.items():
            n = sig[0]
            gl = genL_values(sig, mons)
            acc = out.get((ck, sig), 0)
            for ee, dd in d.items():
                if npow not in dd:
                    continue
                arr = np.asarray(dd[npow]) * (-2 if npow == 1 else 1)
                eexp, xexp = ee[:4 * NE], ee[4 * NE:]
                mm = mom_monomial(eexp, NE)
                xm = sp.Integer(1)
                for i, k in enumerate(xexp):
                    if k:
                        assert i < n
                        xm *= xs[i] ** k
                axes_legs = [p for p in pols if p is not None]
                tot = 0
                for idx in itertools.product(*[list(p.keys()) for p in axes_legs]):
                    sub = arr[idx] if axes_legs else arr
                    nz = np.argwhere(np.abs(sub) > 1e-12)
                    for gE, gLi in nz:
                        term = q(sub[gE, gLi]) * GEN_E[gE] * gl[gLi]
                        for p, i in zip(axes_legs, idx):
                            term *= p[i]
                        tot += term
                acc += sp.expand(tot * mm * xm)
            out[(ck, sig)] = acc
    return out


def dirichlet(poly, n):
    """int over the simplex {x_i >= 0, sum x_i = 1} (Lebesgue in x_1..x_{n-1}) of a polynomial in x_1..x_n"""
    P = sp.Poly(sp.expand(poly), *xs[:n])
    tot = 0
    for mon, c in P.terms():
        num = 1
        for a in mon:
            num *= factorial(a)
        tot += c * sp.Rational(num, factorial(n - 1 + sum(mon)))
    return sp.expand(tot)


def s_integral(expr):
    P = sp.Poly(sp.expand(expr), s_)
    return sp.expand(sum(c * sp.Rational(1, m[0] + 1) for m, c in P.terms()))


def taylor(data, N, parts=None):
    """{ck: finite BPS expression, all derivative patterns with total order <= N, as polynomial in al, be}"""
    pre = prefactors(data, parts)
    out = {}
    for (ck, sig), P in pre.items():
        if P == 0:
            continue
        n = sig[0]
        L = exponent(sig)
        # exp(L) to degree N in (al, be): L is homogeneous of degree 1 in (al, be)
        series = sum(L ** k / factorial(k) for k in range(N + 1))
        prod = sp.expand(P * series)
        # truncate total degree in al, be
        Pp = sp.Poly(prod, *al, *be)
        trunc = sum(c * sp.Mul(*[v ** e for v, e in zip((*al, *be), m)]) for m, c in Pp.terms() if sum(m) <= N)
        val = dirichlet(trunc, n)
        if val.has(s_):
            val = s_integral(val)
        out[ck] = sp.expand(out.get(ck, 0) + val)
    return out


def nodes(sig):
    """L_i = exponent at the simplex vertex x = e_i (sympy, linear in al, be; may contain s)"""
    L = exponent(sig)
    n = sig[0]
    return [sp.expand(L.coeff(xs[i])) for i in range(n)]


def compositions(k, n):
    if n == 1:
        yield (k,)
        return
    for a in range(k + 1):
        for rest in compositions(k - a, n - 1):
            yield (a,) + rest


def taylor_fast(data, N, parts=None):
    """same as taylor(), using int_simplex x^a (sum x_i L_i)^k / k! = sum_{|m|=k} prod L_i^{m_i}/m_i! * Dirichlet(a+m)"""
    pre = prefactors(data, parts)
    out = {}
    for (ck, sig), P in pre.items():
        if P == 0:
            continue
        n = sig[0]
        Ls = nodes(sig)
        Pp = sp.Poly(P, *xs[:n], *al, *be)
        tot = 0
        for mon, c in Pp.terms():
            a = mon[:n]
            dab = sum(mon[n:])
            pref = c * sp.Mul(*[v ** e for v, e in zip((*al, *be), mon[n:])])
            for k in range(0, N - dab + 1):
                for m in compositions(k, n):
                    num = 1
                    for ai, mi in zip(a, m):
                        num *= factorial(ai + mi)
                    w = sp.Rational(num, factorial(n - 1 + sum(a) + k))
                    lp = sp.Integer(1)
                    for Li, mi in zip(Ls, m):
                        if mi:
                            lp *= Li ** mi / factorial(mi)
                    tot += pref * w * lp
        val = sp.expand(tot)
        if val.has(s_):
            val = s_integral(val)
        out[ck] = sp.expand(out.get(ck, 0) + val)
    return out
