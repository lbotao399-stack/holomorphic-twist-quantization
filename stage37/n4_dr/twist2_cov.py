"""Twist two, scalar sector, with covariant derivatives: D_1 on tr (D_+)^a Z (D_+)^(S-a) Z, dimensional reduction.

The operator is entered into the Wick engine with its two-field part (Z Z) and its three-field parts (one gluon
A_+ = n.A from a covariant derivative, the Wilson-line vertex), so all colour factors and signs are automatic:
    (D_+^a Z)^c  ⊃  sum_{j<a} d_+^j ( g f^{cde} A^d_+ d_+^{a-1-j} Z^e ).
One-loop graphs with a Z Z output: gluon exchange {O2, V3, V3}/2, quartic bubble {O2, V4}, Wilson-line graphs
{O3, V3}; plus the self-energy pi_A = -2 per pair (1/2 per leg).  External momenta p_i = u_i mbar (mbar null,
n.mbar = 1); the residue is a homogeneous polynomial in (u1, u2), reconstructed from S+1 samples.
Expected eigenvalues on span{tr D^a Z D^(S-a) Z}: 16 h(j), j even <= S (units g^2 N/16 pi^2; = -32 u h(j)).

A second, independent evaluation of the graphs without the Wilson line (gluon exchange, quartic) is twist2.py
(Feynman parameters in light-cone coordinates); the two are compared graph family by graph family.
"""
import json
import sys
from fractions import Fraction
import numpy as np
import sympy as sp
import engine as E

np.seterr(all="ignore")
NV = np.zeros(10, dtype=complex); NV[0], NV[1] = 1, 1j
MB = np.array([0.5, -0.5j, 0, 0])
Z = np.zeros(10, dtype=complex); Z[4], Z[5] = 1, 1j
ZB = np.conj(Z)
u1s, u2s = sp.symbols("u1 u2")
PI_A = -2


def ndot(p):
    return complex(NV[0] * p[0] + NV[1] * p[1] + NV[2] * p[2] + NV[3] * p[3])


def O2(a, b, nadj):
    def fn(moms):
        f1 = (1j * ndot(moms[0])) ** a
        f2 = (1j * ndot(moms[1])) ** b
        return f1 * f2 * np.einsum("cd,M,N->cMdN", np.eye(nadj), Z, Z)
    return E.Term(f"O2({a},{b})", ["A", "A"], fn)


def wilson(a, pg, pz):
    """sum_{j<a} (i n.(pg+pz))^j (i n.pz)^(a-1-j)."""
    x = 1j * ndot(np.asarray(pg) + np.asarray(pz))
    y = 1j * ndot(pz)
    return sum(x ** j * y ** (a - 1 - j) for j in range(a))


def O3_first(a, b, f, g=1.0):
    """D on letter 1: slots (A^d_M gluon, A^e_N letter-1 Z, A^c_P letter-2 Z)."""
    def fn(moms):
        w = wilson(a, moms[0], moms[1]) * (1j * ndot(moms[2])) ** b
        return g * w * np.einsum("cde,M,N,P->dMeNcP", f, NV, Z, Z)
    return E.Term(f"O3a({a},{b})", ["A", "A", "A"], fn)


def O3_second(a, b, f, g=1.0):
    """D on letter 2: slots (A^c_P letter-1 Z, A^d_M gluon, A^e_N letter-2 Z)."""
    def fn(moms):
        w = (1j * ndot(moms[0])) ** a * wilson(b, moms[1], moms[2])
        return g * w * np.einsum("cde,P,M,N->cPdMeN", f, Z, NV, Z)
    return E.Term(f"O3b({a},{b})", ["A", "A", "A"], fn)


def loop_poly(terms_list, S, x_samples, nroot=12, R=30.0):
    # |p| <= 2: aliasing (|p|/R)^nroot ~ 1e-14; rounding ~ 1e-16 R^S ~ 1e-10 for S <= 4
    design = E.DESIGN24 if S <= 1 else E.DESIGN
    """ZZ-projected residue (16 pi^2 x 1/eps) as polynomial in (u1, u2), symmetrised, divided by i^S, per N."""
    vals = []
    for x in x_samples:
        p1 = 1.0 * MB
        p2 = float(x) * MB
        emf = lambda ext: {ext[0]: p1, ext[1]: p2}
        tot = 0
        for terms, pref in terms_list:
            res = E.residue_ext(terms, ["A", "A"], emf, nroot=nroot, R=R, design=design)
            tot = tot + pref * sum(res.values())
        # colour singlet, ZZ projection: kappa = T_{MN} zb_M zb_N / 4 ; per N (=2), per nadj
        nadj = tot.shape[0]
        T = np.einsum("aMaN->MN", tot) / nadj / 2.0
        kappa = (ZB @ T @ ZB) / 4.0
        gauge = float(np.abs(T[:4, :4]).max())
        vals.append((kappa, gauge))
    A = np.array([[float(x) ** j for j in range(S + 1)] for x in x_samples], dtype=complex)
    c = np.linalg.solve(A, np.array([v[0] for v in vals]))
    c = c / (1j) ** S
    poly = 0
    for j in range(S + 1):
        cr = Fraction(c[j].real).limit_denominator(2000)
        assert abs(c[j].imag) < 1e-6 and abs(float(cr) - c[j].real) < 1e-6, (S, j, c[j])
        poly += sp.Rational(cr.numerator, cr.denominator) * u1s ** (S - j) * u2s ** j
    sym = sp.expand((poly + poly.subs({u1s: u2s, u2s: u1s}, simultaneous=True)) / 2)
    return sym, max(v[1] for v in vals)


def run(Smax=4):
    f, N = E.su2()
    nadj = 3
    rep = {}
    Slist = [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else list(range(0, Smax + 1))
    for S in Slist:
        xs = [Fraction(k + 2, 3) for k in range(S + 1)]
        nb = S // 2 + 1
        D1 = sp.zeros(nb, nb)
        fam = {}
        gmax = 0.0
        for a in range(nb):
            b = S - a
            o2 = O2(a, b, nadj)
            fams = {"gluon exchange": [([o2, E.V_AAA(f), E.V_AAA(f)], 0.5)],
                    "quartic": [([o2, E.V_AAAA(f)], 1.0)]}
            wl = []
            if a > 0:
                wl.append(([O3_first(a, b, f), E.V_AAA(f)], 1.0))
            if b > 0:
                wl.append(([O3_second(a, b, f), E.V_AAA(f)], 1.0))
            if wl:
                fams["Wilson line"] = wl
            total = 0
            for name, tl in fams.items():
                poly, gauge = loop_poly(tl, S, xs)
                gmax = max(gmax, gauge)
                fam[f"a={a}: {name}"] = str(poly)
                total += poly
            # operator form of the input itself (symmetrised), divided by i^S: 1/2 (u1^a u2^b + u1^b u2^a)
            tree = sp.expand((u1s ** a * u2s ** b + u1s ** b * u2s ** a) / 2)
            kern = sp.expand(total + PI_A * tree)
            # expand the output on the operators O2(k, S-k), whose symmetrised forms are
            # 1/2 (u1^k u2^(S-k) + u1^(S-k) u2^k)  (k < S/2)  and  u1^k u2^k  (k = S/2)
            P = sp.Poly(kern, u1s, u2s)
            for k in range(nb):
                coeff = P.coeff_monomial(u1s ** k * u2s ** (S - k))
                D1[k, a] += -4 * coeff * (1 if 2 * k == S else 2)
        evs = sorted(sp.nsimplify(e) for e, m in D1.eigenvals().items() for _ in range(m))
        target = sorted(sp.Rational(16) * sp.Rational(sum(Fraction(1, k) for k in range(1, j + 1)).numerator,
                                                      sum(Fraction(1, k) for k in range(1, j + 1)).denominator)
                        for j in range(0, S + 1, 2))
        rep[f"S={S}"] = {"D1 matrix (symmetric basis)": str(D1.tolist()), "eigenvalues": [str(e) for e in evs],
                         "target 16 h(j)": [str(t) for t in target], "match": [sp.simplify(x - y) == 0 for x, y in zip(evs, target)] == [True] * len(target),
                         "gauge-field output max": gmax, "families": fam}
        print(S, rep[f"S={S}"]["eigenvalues"], rep[f"S={S}"]["target 16 h(j)"], flush=True)
    return rep


if __name__ == "__main__":
    Smax = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 4
    rep = run(Smax)
    tag = sys.argv[2].replace(",", "_") if len(sys.argv) > 2 else f"S{Smax}"
    json.dump(rep, open(f"out/twist2_cov_{tag}.json", "w"), indent=1)
    print(json.dumps(rep, indent=1))
