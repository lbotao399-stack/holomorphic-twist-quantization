"""Stage 16: Q_n on gauge-covariant operators of the original theory, with covariant derivatives.

Physical letters (matrix valued, planar part):
    phib            antichiral scalar
    lamb1, lamb2    gaugino components  lambda-bar_{dot 1}, lambda-bar_{dot 2}
    psi             the closed completion  psi_1 + Fbar^+   of the matter fermion
    F               the closed completion  F^{2,0} + lambda_2^+  of the field strength
each carrying holomorphic covariant derivatives D_1, D_2 (a polynomial in the symbols of D on that letter).

Exact map to the holomorphic letters (Proposition 10.3 of the paper; the transfer sets the
holomorphic connection to zero, so D_a -> d_a):
    phib -> gamma,   lamb1 -> -(i/2) d_2 c,   lamb2 -> (i/2) d_1 c,   psi -> -beta,   F -> i b.
Inverse on outputs (covariantisation, symmetrised derivatives):  gamma -> phib, beta -> -psi, b -> -i F, and
a ghost carrying the derivative polynomial G (G(0) = 0), with G_d its part of degree d:
    c G  ->  sum_d (2i/d) [ (d_y G_d) lamb1 - (d_x G_d) lamb2 ].
Then   Q_n^phys = (inverse map) o Q_n^hol o (map),  Q_n^hol the fan-graph formula (stage 15/16).

Units: Q_n in units of kappa^n, kappa = g^2 N / (16 pi^2).
"""
import os, sys, json, itertools
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "stage15"))
from qops import qv, add, comb, scale, eps, Q0, lam
from qn import Qn

I = sp.I
PHYS = ["phib", "lamb1", "lamb2", "psi", "F"]


def to_hol(state):
    out = {}
    for word, G in state.items():
        new, coeff = [], sp.sympify(G)
        for i, L in enumerate(word):
            qx, qy = qv(i)
            if L == "phib":
                new.append("g")
            elif L == "lamb1":
                new.append("c"); coeff = coeff * (-I / 2) * qy
            elif L == "lamb2":
                new.append("c"); coeff = coeff * (I / 2) * qx
            elif L == "psi":
                new.append("be"); coeff = -coeff
            elif L == "F":
                new.append("b"); coeff = coeff * I
            else:
                raise ValueError(L)
        add(out, tuple(new), sp.expand(coeff))
    return out


def to_phys(state):
    """covariant representative; fails (returns None for the term) if a ghost carries no derivative"""
    out = {}
    for word, G in state.items():
        terms = [((), sp.expand(G))]
        for i, L in enumerate(word):
            qx, qy = qv(i)
            nxt = []
            for w, P in terms:
                if L == "g":
                    nxt.append((w + ("phib",), P))
                elif L == "be":
                    nxt.append((w + ("psi",), -P))
                elif L == "b":
                    nxt.append((w + ("F",), -I * P))
                elif L == "c":
                    poly = sp.Poly(P, qx, qy)
                    p1, p2 = 0, 0
                    for (ex, ey), cf in poly.terms():
                        d = ex + ey
                        if d == 0:
                            raise ValueError("a ghost without derivative: the operator is not gauge covariant")
                        mono = cf * qx ** ex * qy ** ey
                        p1 += sp.Rational(2, d) * I * sp.diff(mono, qy)
                        p2 += -sp.Rational(2, d) * I * sp.diff(mono, qx)
                    if sp.expand(p1) != 0:
                        nxt.append((w + ("lamb1",), sp.expand(p1)))
                    if sp.expand(p2) != 0:
                        nxt.append((w + ("lamb2",), sp.expand(p2)))
            terms = nxt
        for w, P in terms:
            add(out, w, P)
    return out


def Qphys(state, n):
    return to_phys(Qn(to_hol(state), n))


def show(state):
    """readable form: each letter with its derivative monomial, D1^a D2^b"""
    lines = []
    for word, G in sorted(state.items(), key=lambda t: t[0]):
        vs = [v for i in range(len(word)) for v in qv(i)]
        for mon, cf in sp.Poly(sp.expand(G), *vs).terms():
            parts = []
            for i, L in enumerate(word):
                ex, ey = mon[2 * i], mon[2 * i + 1]
                d = ("D1^%d " % ex if ex > 1 else "D1 " if ex == 1 else "") + ("D2^%d " % ey if ey > 1 else "D2 " if ey == 1 else "")
                parts.append(d + L)
            lines.append(f"({sp.nsimplify(cf)})  " + "  .  ".join(parts))
    return lines


def op(word, derivs=None):
    """a word of physical letters; derivs[i] = (a, b) puts D1^a D2^b on letter i"""
    G = sp.Integer(1)
    for i, (a, b_) in (derivs or {}).items():
        qx, qy = qv(i)
        G = G * qx ** a * qy ** b_
    return {tuple(word): G}


if __name__ == "__main__":
    log = {}
    # consistency of the two maps: to_hol o to_phys = identity on outputs
    ok = True
    for w, d in [(("phib", "psi"), None), (("F", "F"), None), (("phib", "psi"), {0: (1, 0), 1: (0, 1)}),
                 (("lamb1", "F"), None), (("F", "F", "F"), None), (("psi", "F"), {1: (2, 0)})]:
        for n in (1, 2):
            h = Qn(to_hol(op(w, d)), n)
            if h:
                ok = ok and not comb(to_hol(to_phys(h)), scale(h, -1))
    log["map(covariantisation(Y)) = Y on the outputs tested"] = ok

    ex = {}
    ex["Q1 [ phib . psi ]   (Konishi; adjacent pair)"] = show(Qphys(op(("phib", "psi")), 1))
    ex["Q1 [ psi . phib ]"] = show(Qphys(op(("psi", "phib")), 1))
    ex["Q1 [ D1 phib . psi ]"] = show(Qphys(op(("phib", "psi"), {0: (1, 0)}), 1))
    ex["Q1 [ phib . D1 psi ]"] = show(Qphys(op(("phib", "psi"), {1: (1, 0)}), 1))
    ex["Q1 [ D1 phib . D2 psi ]"] = show(Qphys(op(("phib", "psi"), {0: (1, 0), 1: (0, 1)}), 1))
    ex["Q1 [ D1 D2 phib . psi ]"] = show(Qphys(op(("phib", "psi"), {0: (1, 1)}), 1))
    ex["Q1 [ lamb1 . F ]"] = show(Qphys(op(("lamb1", "F")), 1))
    ex["Q1 [ F . lamb2 ]"] = show(Qphys(op(("F", "lamb2")), 1))
    ex["Q1 [ phib . F ]"] = show(Qphys(op(("phib", "F")), 1))
    ex["Q1 [ F . F ]"] = show(Qphys(op(("F", "F")), 1))
    ex["Q1 [ psi . F ]"] = show(Qphys(op(("psi", "F")), 1))
    ex["Q1 [ psi . psi ]"] = show(Qphys(op(("psi", "psi")), 1))
    ex["Q1 [ D1 F . F ]"] = show(Qphys(op(("F", "F"), {0: (1, 0)}), 1))
    ex["Q2 [ F . F . F ]"] = show(Qphys(op(("F", "F", "F")), 2))
    ex["Q2 [ lamb1 . F . F ]"] = show(Qphys(op(("lamb1", "F", "F")), 2))
    ex["Q2 [ phib . psi . F ]"] = show(Qphys(op(("phib", "psi", "F")), 2))
    ex["Q2 [ psi . psi . psi ]"] = show(Qphys(op(("psi", "psi", "psi")), 2))
    ex["Q2 [ phib . F . F ]"] = show(Qphys(op(("phib", "F", "F")), 2))
    log["examples (units kappa^n; lambda = antichiral cubic coupling)"] = ex

    # the complete Q1 on pairs of physical letters with up to two covariant derivatives
    table = {}
    for X, Y in itertools.product(PHYS, repeat=2):
        for dx in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]:
            for dy in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]:
                if sum(dx) + sum(dy) > 2:
                    continue
                r = Qphys(op((X, Y), {0: dx, 1: dy}), 1)
                if r:
                    key = f"D1^{dx[0]} D2^{dx[1]} {X}  .  D1^{dy[0]} D2^{dy[1]} {Y}"
                    table[key] = show(r)
    log["number of non-zero entries of Q1 on pairs of physical letters with at most two covariant derivatives"] = len(table)
    json.dump({"Q1 table": table, **log}, open(os.path.join(HERE, "physical_Q.json"), "w"), indent=1, default=str)
    for k, v in log.items():
        if isinstance(v, dict):
            print(k)
            for kk, vv in v.items():
                print("  ", kk)
                for line in vv:
                    print("        ", line)
        else:
            print(k, ":", v)
