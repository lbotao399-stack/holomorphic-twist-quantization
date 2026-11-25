"""Stage 6: integrate the anomaly wheels and compare the two sides.

Each ordering contributes  int d^4q/(2pi)^4 N(q) exp(-eps q^2) C(q+P1) C(q+P2),
C(k) = int_eps^L exp(-t k^2) dt.  N is a homogeneous quadratic form in all
momenta, so the part of second order in the external momenta is a sum of six
elementary integrals over (t, s), functions of x = eps/L only.

Counting (corrected in stage 11).  An ordering (X, Y, Z) is the wheel with the marked
edge between Z and X and the loop momentum routed Z -> X -> Y; it contains every Wick
pattern of that marked edge, both orientations of the charge flow.  The ordering
(Z, Y, X) is the same set of graphs with the loop momentum reversed.  The defect contains
(1/2){I,I}, that is {I_Z, I_X} once, so it is the sum over the three cyclic orderings,
equal to HALF the sum over all six.  The first version of this script summed all six.
"""
import os, json, pickle, itertools
import sympy as sp

OUT = os.path.dirname(os.path.abspath(__file__))
BASE = sp.symbols("q0:4 b0:4 c0:4")
q, b, c = BASE[0:4], BASE[4:8], BASE[8:12]
t, s, x = sp.symbols("t s x", positive=True)
PEXT = {"A": [-(u + v) for u, v in zip(b, c)], "B": list(b), "C": list(c)}
BG0 = 96

a = x + t + s
def elem(i, j, n):
    return sp.integrate(sp.integrate(t**i * s**j / a**n, (t, x, 1)), (s, x, 1))
KEYS = [(2, 0, 4), (1, 1, 4), (0, 2, 4), (1, 0, 3), (0, 1, 3), (0, 0, 2)]
ELEM_EPS = {k: sp.simplify(elem(*k)) for k in KEYS}                 # marked edge exp(-eps q^2)
def elem0(i, j, n):
    return sp.integrate(sp.integrate(t**i * s**j / (t + s)**n, (t, x, 1)), (s, x, 1))
ELEM_0 = {k: sp.simplify(elem0(*k)) for k in KEYS}                  # marked edge 1 (the eps = 0 bracket)
# The one-loop defect inserts  Q I + (1/2){I,I}_eps = (1/2)({I,I}_eps - {I,I}_0)  by the classical
# master equation, so the marked edge carries exp(-eps q^2) - 1.
ELEM = {k: sp.simplify(ELEM_EPS[k] - ELEM_0[k]) for k in KEYS}


def second_order(N, order):
    """coefficient polynomial in (t,s) over powers of a, for the O(p^2) part"""
    X, Y, _ = order
    P1 = PEXT[X]; P2 = [u + v for u, v in zip(PEXT[X], PEXT[Y])]
    beta = [t * u + s * v for u, v in zip(P1, P2)]
    gamma = t * sum(u**2 for u in P1) + s * sum(u**2 for u in P2)
    Np = sp.Poly(sp.expand(N), *q)
    N2 = sum(cf * sp.prod([qq**e for qq, e in zip(q, mon)]) for mon, cf in Np.terms() if sum(mon) == 2)
    N1 = sum(cf * sp.prod([qq**e for qq, e in zip(q, mon)]) for mon, cf in Np.terms() if sum(mon) == 1)
    N0 = sum(cf for mon, cf in Np.terms() if sum(mon) == 0)
    trN2 = sum(sp.Poly(N2, *q).coeff_monomial(qq**2) for qq in q) if N2 != 0 else 0
    sub = dict(zip(q, beta))
    u = sp.symbols("u_inv")                    # u = 1/a,  a = eps + t + s
    expr = (trN2 * u / 2) * (sum(w_**2 for w_ in beta) * u - gamma) \
        + (sp.sympify(N2).subs(sub) if N2 != 0 else 0) * u**2 \
        - (sp.sympify(N1).subs(sub) if N1 != 0 else 0) * u + N0
    expr = sp.expand(expr * u**2)              # overall 1/(16 pi^2 a^2); the 16 pi^2 is restored at the end
    total = 0
    for mon, cf in sp.Poly(expr, t, s, u).terms():
        total += cf * ELEM[(int(mon[0]), int(mon[1]), int(mon[2]))]
    return sp.expand(total)


def main():
    wheels = pickle.load(open(os.path.join(OUT, "wheels.pkl"), "rb"))
    theta = {}
    for (side, order), W in wheels.items():
        for mono, N in W.items():
            theta.setdefault(side, {}).setdefault(mono, 0)
            theta[side][mono] += second_order(N, order) / 2          # six orderings count every graph twice
    # momenta in holomorphic (v) and antiholomorphic (w) components
    wB, vB_ = sp.symbols("wB1 wB2"), sp.symbols("vB1 vB2")
    wC, vC_ = sp.symbols("wC1 wC2"), sp.symbols("vC1 vC2")
    def to_wv(p, w, v):
        return {p[2]: -(w[0] + v[0]) / 2, p[3]: (w[0] - v[0]) / (2 * sp.I), p[0]: -(w[1] + v[1]) / 2, p[1]: sp.I * (w[1] - v[1]) / 2}
    sub = {}; sub.update(to_wv(b, wB, vB_)); sub.update(to_wv(c, wC, vC_))
    # restriction of the background to the holomorphic fields (stage-6 dictionary):
    #   V -> (g1, -i g1, g2, i g2),   D -> -(v2 g1 + v1 g2)
    gB, gC = sp.symbols("g1B g2B"), sp.symbols("g1C g2C")
    legB = [gB[0], -sp.I * gB[0], gB[1], sp.I * gB[1], -(vB_[1] * gB[0] + vB_[0] * gB[1])]
    legC = [gC[0], -sp.I * gC[0], gC[1], sp.I * gC[1], -(vC_[1] * gC[0] + vC_[0] * gC[1])]
    L = sp.log(x)
    def limit(e):
        e = sp.expand(e)
        return sp.expand(sp.series(e, x, 0, 1).removeO()) if e.has(x) else e
    # leg A: the ghost c, or the gaugino lamb -> (i v2/2) c, (-i v1/2) c with the momentum of leg A
    vA = [-(vB_[0] + vC_[0]), -(vB_[1] + vC_[1])]
    legA = {BG0: 1, BG0 + 11: sp.I * vA[1] / 2, BG0 + 12: -sp.I * vA[0] / 2}
    parts, res = {}, {}
    for side in ("phys", "hol"):
        acc = {}
        for mono, val in theta[side].items():
            xA = [g_ for g_ in mono if g_ in legA]
            xB = [g_ for g_ in mono if BG0 + 1 <= g_ <= BG0 + 5]
            yC = [g_ for g_ in mono if BG0 + 6 <= g_ <= BG0 + 10]
            assert len(xA) == len(xB) == len(yC) == 1
            iB, iC = xB[0] - BG0 - 1, yC[0] - BG0 - 6
            key = ("c" if xA[0] == BG0 else "lamb") + " " + \
                  ("VV" if (iB < 4 and iC < 4) else ("DD" if (iB == 4 and iC == 4) else "VD"))
            acc[key] = acc.get(key, 0) + sp.expand(val.subs(sub, simultaneous=True)) * legA[xA[0]] * legB[iB] * legC[iC]
        parts[side] = {k_: limit(v) for k_, v in acc.items()}
        res[side] = sp.expand(sum(parts[side].values()))
    X = (gB[0] * gC[1] - gC[0] * gB[1]) * (vB_[0] * vC_[1] - vB_[1] * vC_[0])
    report = {}
    for side in ("phys", "hol"):
        print(f"\n{side}: (c; a_B, a_C) functional at second order, units 1/(16 pi^2)")
        for k, v in parts[side].items():
            print(f"   from background legs {k}:  finite = {sp.factor(v.subs(L, 0))},  log(eps/L) coefficient = {sp.factor(v.coeff(L, 1))}")
        tot = res[side]
        print(f"   total: finite = {sp.factor(tot.subs(L, 0))},  log coefficient = {sp.factor(tot.coeff(L, 1))}")
        ratio = sp.simplify(tot.subs(L, 0) / X)
        report[side] = {"total": str(sp.factor(tot.subs(L, 0))), "log": str(sp.factor(tot.coeff(L, 1))),
                        "coefficient of X": str(ratio), **{k: str(sp.factor(v)) for k, v in parts[side].items()}}
        print("   total / X =", ratio)
    diff = sp.factor(sp.expand(res["phys"] - res["hol"]))
    print("\nphys - hol on holomorphic backgrounds:", diff)
    # normalisation: X against the restriction of eps tr(c dV dV) = -2 eps^{mu nu rho sigma} b_mu c_rho c V_nu(B) V_sigma(C)
    Aeps = 0
    for mu in range(4):
        for nu in range(4):
            for rho in range(4):
                for si in range(4):
                    e_ = sp.LeviCivita(mu, nu, rho, si)
                    if e_:
                        Aeps += -2 * e_ * b[mu] * c[rho] * legB[nu] * legC[si]
    Aeps = sp.expand(Aeps.subs(sub, simultaneous=True))
    kappa = sp.simplify(Aeps / X)
    print("restriction of eps tr(c dV dV) = (", kappa, ") * X")
    report["A_eps over X"] = str(kappa)
    report["difference"] = str(diff)
    json.dump(report, open(os.path.join(OUT, "integrate.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
