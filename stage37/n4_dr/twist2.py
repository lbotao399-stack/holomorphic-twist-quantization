"""Twist two, scalar sector: D_1 on span{ tr (n.d)^a Z (n.d)^(S-a) Z }, Z = A_4 + i A_5, n null, dimensional reduction.

Ordered kernel on monomials m_a = (n.k1)^a (n.k2)^(S-a) (k_i: momentum of letter i, units g^2 N / 16 pi^2 per 1/eps):
    kernel(m_a) = - G(a) + Q(a) + pi_A m_a ,   D_1 = -4 kernel,
  G(a): UV pole of int (k1 + p1).(k2 + p2) (n.k1)^a (n.k2)^(S-a) / (l^2 (l-p1)^2 (l-q)^2),  k1 = l, k2 = q - l
        (gluon exchange; the prefactor -1 and the quartic coefficient +1 on Z Z are those of the S = 0 engine run,
         c_gluon = +1, c_quartic(20') = +1; pi_A = -2 from the scalar self-energy);
  Q(a): UV pole of int (n.k1)^a (n.k2)^(S-a) / (l^2 (q-l)^2)  (quartic bubble).
External momenta p_i = u_i mbar with mbar null, n.mbar = 1, so the residue is a polynomial in u1 = n.p1, u2 = n.p2.

Method A: Feynman parameters, F_0 = (Laplacian N)(c)/4 (the momentum form m vanishes for these kinematics), exact
          rational arithmetic in light-cone coordinates l = s n + t mbar + l_perp.
Method B: large-l expansion of the integrand (contour average in the scale) and exact sphere average over the
          600-cell 11-design, numerically, at S+1 values of (u1, u2), then rational reconstruction.
Expected eigenvalues on the cyclic (symmetric) subspace: 16 h(j), j even <= S  (= -32 u h(j)).

kernel_matrix: gluon exchange + quartic + self-energy only, i.e. ordinary derivatives d_+ -- a NEGATIVE CONTROL: it
fails (S = 2 gives 16/3 instead of 24), because in Feynman gauge the harmonic sums come from the gluons in the
covariant derivatives.  kernel_matrix_cov adds the Wilson-line graphs (W1: gluon from the D_+ of one letter to the line
of the other, W2: to its own line) and gives 16 h(j) for every j <= 6, two-site and cyclic.
"""
import json
from fractions import Fraction
import numpy as np
import sympy as sp
from engine import DESIGN

np.seterr(all="ignore")
s, t, r, u1, u2, a1, a2 = sp.symbols("s t r u1 u2 a1 a2")
PI_A = -2
C_GLUON_PREF = -1
C_QUARTIC_ZZ = 1


def lap(expr):
    """Euclidean Laplacian in l = s n + t mbar + l_perp (2 transverse dims), l.l = 2 s t + r, r = |l_perp|^2."""
    e = sp.expand(expr)
    out = 2 * sp.diff(e, s, t)
    # transverse: for f(r), lap_perp f = 4 f'(r) + 4 r f''(r)  (2 dims)
    out += 4 * sp.diff(e, r) + 4 * r * sp.diff(e, r, 2)
    return sp.expand(out)


def simplex2(expr):
    """int over a1, a2 >= 0, a1 + a2 <= 1 of a polynomial."""
    p = sp.Poly(sp.expand(expr), a1, a2)
    tot = 0
    for (i, j), c in p.terms():
        tot += c * sp.factorial(i) * sp.factorial(j) / sp.factorial(i + j + 2)
    return sp.expand(tot)


def G_methodA(a, S):
    # l = s n + t mbar + perp ; n.l = t, mbar.l = s, l.l = 2st + r ; p1 = u1 mbar, q = (u1+u2) mbar
    nk1 = t
    nk2 = (u1 + u2) - t
    dotN = 2 * u2 * s - 2 * s * t - r  # (l + p1).(q - l + p2)
    N = dotN * nk1 ** a * nk2 ** (S - a)
    F0 = lap(N) / 4
    # c = a1 p1 + a2 q : s_c = 0, t_c = a1 u1 + a2 (u1 + u2), r_c = 0
    F0c = F0.subs({s: 0, r: 0}).subs(t, a1 * u1 + a2 * (u1 + u2))
    return simplex2(F0c)


def Q_methodA(a, S):
    return sp.expand((u1 + u2) ** S * sp.factorial(a) * sp.factorial(S - a) / sp.factorial(S + 1))


# ----------------------------------------------------------------------------- method B
NV = np.array([1, 1j, 0, 0])
MB = np.array([0.5, -0.5j, 0, 0])


def dot(x, y):
    return np.sum(x * y, axis=-1)


def pole_numeric(numfn, dens, R=60.0, nroot=32):
    """<[Lambda^4 f(Lambda lhat)]_{Lambda^0}>_{S^3} for f = numfn(l) / prod dens(l)."""
    acc = 0
    for lh in DESIGN:
        for k in range(nroot):
            Lam = R * np.exp(2j * np.pi * k / nroot)
            l = Lam * lh
            val = numfn(l)
            for d in dens:
                val = val / dot(l - d, l - d)
            acc += val * Lam ** 4
    return acc / (len(DESIGN) * nroot)


def fit_poly(vals_fn, S):
    """Homogeneous degree-S polynomial in (u1, u2) from values at (1, x_k)."""
    xs = [Fraction(k + 1, 3) for k in range(S + 1)]
    A = np.array([[float(x) ** j for j in range(S + 1)] for x in xs], dtype=complex)
    b = np.array([vals_fn(1.0, float(x)) for x in xs], dtype=complex)
    c = np.linalg.solve(A, b)  # coefficient of u1^(S-j) u2^j
    out = 0
    for j in range(S + 1):
        cr = Fraction(c[j].real).limit_denominator(10000)
        assert abs(c[j].imag) < 1e-7 and abs(float(cr) - c[j].real) < 1e-7, (c[j], cr)
        out += sp.Rational(cr.numerator, cr.denominator) * u1 ** (S - j) * u2 ** j
    return sp.expand(out)


def G_methodB(a, S):
    def vals(x1, x2):
        p1 = x1 * MB
        p2 = x2 * MB
        q = p1 + p2
        def num(l):
            k1 = l
            k2 = q - l
            return dot(k1 + p1, k2 + p2) * dot(NV, k1) ** a * dot(NV, k2) ** (S - a)
        return pole_numeric(num, [0 * MB, p1, q])
    return fit_poly(vals, S)


def Q_methodB(a, S):
    def vals(x1, x2):
        q = (x1 + x2) * MB
        def num(l):
            return dot(NV, l) ** a * dot(NV, q - l) ** (S - a)
        return pole_numeric(num, [0 * MB, q])
    return fit_poly(vals, S)


def harmonic(j):
    return sum(Fraction(1, k) for k in range(1, j + 1))


def kernel_matrix(S, method="A"):
    Gf = G_methodA if method == "A" else G_methodB
    Qf = Q_methodA if method == "A" else Q_methodB
    M = sp.zeros(S + 1, S + 1)
    for a in range(S + 1):
        out = C_GLUON_PREF * Gf(a, S) + C_QUARTIC_ZZ * Qf(a, S) + PI_A * u1 ** a * u2 ** (S - a)
        P = sp.Poly(sp.expand(out), u1, u2)
        for (i, j), c in P.terms():
            M[i, a] += c
    return M


def run(Smax=4, methods=("A", "B")):
    rep = {}
    for S in range(0, Smax + 1):
        res = {}
        mats = {}
        for meth in methods:
            if meth == "B" and S > 4:
                continue
            Kmat = kernel_matrix(S, meth)
            D1 = -4 * Kmat
            mats[meth] = D1
            # symmetric (cyclic) subspace: m_a + m_{S-a}
            basis = []
            for a in range(S // 2 + 1):
                v = sp.zeros(S + 1, 1)
                v[a] += 1
                v[S - a] += 1
                basis.append(v)
            Bm = sp.Matrix.hstack(*basis)
            # D1 preserves the symmetric subspace: solve D1 Bm = Bm X
            X = (Bm.T * Bm).inv() * Bm.T * D1 * Bm
            assert sp.simplify(D1 * Bm - Bm * X) == sp.zeros(S + 1, len(basis))
            ev = sorted([sp.nsimplify(e) for e, m in X.eigenvals().items() for _ in range(m)])
            res[f"method {meth}: eigenvalues on cyclic subspace"] = [str(e) for e in ev]
            res[f"method {meth}: full ordered spectrum"] = sorted(str(sp.nsimplify(e)) for e, m in D1.eigenvals().items() for _ in range(m))
        if "A" in mats and "B" in mats:
            res["A == B (matrix)"] = bool(sp.simplify(mats["A"] - mats["B"]) == sp.zeros(S + 1, S + 1))
        target = sorted(str(sp.Rational(16) * sp.Rational(harmonic(j).numerator, harmonic(j).denominator)) for j in range(0, S + 1, 2))
        res["target 16 h(j), j even <= S"] = target
        res["match"] = sorted(res[f"method A: eigenvalues on cyclic subspace"]) == sorted(target)
        rep[f"S={S}"] = res
    return rep


# ----------------------------------------------------------------------------- Wilson-line graphs (method A)
x = sp.symbols("x")


def W1_methodA(a, b):
    """D on letter 1, gluon to the line of letter 2: int_0^1 dx [(u1 + x u2)^a - u1^a]/(x u2) ((1-x) u2)^b (2-x) u2."""
    if a == 0:
        return sp.Integer(0)
    wil = sp.cancel(((u1 + x * u2) ** a - u1 ** a) / (x * u2))
    return sp.expand(sp.integrate(sp.expand(wil * ((1 - x) * u2) ** b * (2 - x) * u2), (x, 0, 1)))


def W2_methodA(a, b):
    """D on letter 1, gluon back to its own line: int_0^1 dx [u1^a - ((1-x) u1)^a]/(x u1) (2-x) u1 u2^b."""
    if a == 0:
        return sp.Integer(0)
    wil = sp.cancel((u1 ** a - ((1 - x) * u1) ** a) / (x * u1))
    return sp.expand(sp.integrate(sp.expand(wil * (2 - x) * u1), (x, 0, 1)) * u2 ** b)


def mirror(expr):
    return sp.expand(expr.subs({u1: u2, u2: u1}, simultaneous=True))


def wilson_family(a, S, pW1, pW2):
    """Sum over the covariant derivatives of both letters (operator form symmetrised in u1 <-> u2)."""
    b = S - a
    tot = pW1 * W1_methodA(a, b) + pW2 * W2_methodA(a, b)
    # D on letter 2: mirror of (b, a)
    tot += pW1 * mirror(W1_methodA(b, a)) + pW2 * mirror(W2_methodA(b, a))
    return sp.expand(tot)


# Wilson-line prefactors: fixed once against the engine families at S = 1, 2 (twist2_cov.py, 8 equations,
# consistent solution pW1 = 1, pW2 = -1); the S >= 3 polynomials are then predictions checked against the engine.
PW1, PW2 = 1, -1


def kernel_matrix_cov(S):
    """Ordered kernel on m_a with the covariant-derivative (Wilson-line) graphs; D_1 = -4 (kernel)."""
    M = sp.zeros(S + 1, S + 1)
    for a in range(S + 1):
        out = (C_GLUON_PREF * G_methodA(a, S) + C_QUARTIC_ZZ * Q_methodA(a, S)
               + wilson_family(a, S, PW1, PW2) + PI_A * u1 ** a * u2 ** (S - a))
        P = sp.Poly(sp.expand(out), u1, u2)
        for (i, j), c in P.terms():
            M[i, a] += c
    return -4 * M


def run_cov(Smax=6):
    rep = {}
    for S in range(Smax + 1):
        D1 = kernel_matrix_cov(S)
        basis = []
        for a in range(S // 2 + 1):
            v = sp.zeros(S + 1, 1)
            v[a] += 1
            v[S - a] += 1
            basis.append(v)
        Bm = sp.Matrix.hstack(*basis)
        X = (Bm.T * Bm).inv() * Bm.T * D1 * Bm
        closed = sp.simplify(D1 * Bm - Bm * X) == sp.zeros(S + 1, len(basis))
        ev = sorted(sp.nsimplify(e) for e, m in X.eigenvals().items() for _ in range(m))
        target = sorted(16 * sp.Rational(harmonic(j).numerator, harmonic(j).denominator) for j in range(0, S + 1, 2))
        full = sorted(sp.nsimplify(e) for e, m in D1.eigenvals().items() for _ in range(m))
        rep[f"S={S}"] = {"cyclic eigenvalues": [str(e) for e in ev], "target 16 h(j), j even": [str(t) for t in target],
                         "match": ev == target, "cyclic subspace invariant": bool(closed),
                         "ordered (two-site) spectrum": [str(e) for e in full],
                         "two-site target 16 h(j), j <= S (all j)": [str(16 * sp.Rational(harmonic(j).numerator, harmonic(j).denominator)) for j in range(S + 1)]}
    return rep


def compare_with_engine(paths=("out/twist2_cov_S2.json", "out/twist2_cov_3_4.json")):
    """Family by family: engine polynomial (symmetrised operator form of O2(a, S-a)) vs method A."""
    out = {}
    for pth in paths:
        try:
            r = json.load(open(pth))
        except FileNotFoundError:
            continue
        for Skey, v in r.items():
            S = int(Skey.split("=")[1])
            for a in range(S // 2 + 1):
                b = S - a
                sym = lambda e: sp.expand((e + mirror(e)) / 2)
                pred = {"gluon exchange": sym(sp.Rational(1, 2) * (C_GLUON_PREF * G_methodA(a, S) + C_GLUON_PREF * G_methodA(b, S))),
                        "quartic": sym(sp.Rational(1, 2) * (Q_methodA(a, S) + Q_methodA(b, S))),
                        "Wilson line": sym(sp.Rational(1, 2) * (wilson_family(a, S, PW1, PW2) + mirror(wilson_family(a, S, PW1, PW2))))}
                for fam, p in pred.items():
                    key = f"a={a}: {fam}"
                    if key in v["families"]:
                        eng = sp.sympify(v["families"][key])
                        out[f"S={S} {key}"] = {"engine": str(eng), "method A": str(p), "equal": sp.simplify(eng - p) == 0}
    return out


if __name__ == "__main__":
    rep = {"covariant (with Wilson-line graphs)": run_cov(6),
           "negative control: ordinary derivatives, S <= 2": run(2, methods=("A",)),
           "engine comparison, family by family": compare_with_engine()}
    print(json.dumps({k: (v if k != "engine comparison, family by family" else {kk: vv["equal"] for kk, vv in v.items()}) for k, v in rep.items()}, indent=1))
    json.dump(rep, open("out/twist2_methodA.json", "w"), indent=1)
