"""Stage 11: integrate the operator wheels of konishi_direct.py and compare.

Each ordering (X, Y, Z) contributes
    int d^4q/(2 pi)^4  N(q) (exp(-eps q^2) - 1) C(q + P1) C(q + P2),   C(k) = int_eps^L exp(-t k^2) dt,
with P1 = p_X, P2 = p_X + p_Y.  N is homogeneous in all momenta (degree 0, 1 or 2 according to the
legs), so the local part is a combination of six elementary integrals over (t, s).  With x = eps/L,

    J(i,j,n) = lim_{x->0} int_x^1 int_x^1 t^i s^j [ (x+t+s)^-n - (t+s)^-n ] dt ds
             = int_1^oo int_1^oo u^i v^j [ (1+u+v)^-n - (u+v)^-n ] du dv           (i + j = n - 2),

which converge: there is no logarithm of eps/L.  Closed forms, l = log(3/2):
    J(0,0,2) = -l,   J(1,0,3) = -l/2 - 1/12,   J(2,0,4) = -l/3 - 17/216,   J(1,1,4) = -l/6 - 17/216.
"""
import os, json, pickle, itertools, math
import sympy as sp

OUT = os.path.dirname(os.path.abspath(__file__))
BASE = sp.symbols("q0:4 b0:4 c0:4")
q, b, c = BASE[0:4], BASE[4:8], BASE[8:12]
t, s, u = sp.symbols("t s u_inv", positive=True)
ell = sp.Symbol("l")                                   # log(3/2)
R = sp.Rational
J = {(0, 0, 2): -ell, (1, 0, 3): -ell / 2 - R(1, 12), (0, 1, 3): -ell / 2 - R(1, 12),
     (2, 0, 4): -ell / 3 - R(17, 216), (0, 2, 4): -ell / 3 - R(17, 216), (1, 1, 4): -ell / 6 - R(17, 216)}
PEXT = {"A": [-(x + y) for x, y in zip(b, c)], "B": list(b), "C": list(c)}
BG0 = 96
ETA = BG0
NAME = {BG0 + 1: "c(B)", BG0 + 2: "lamb1(B)", BG0 + 3: "lamb2(B)", BG0 + 4: "c(C)", BG0 + 5: "lamb1(C)", BG0 + 6: "lamb2(C)"}


def check_J(m=1500):
    """midpoint rule in the variables a = 1/u, b = 1/v on the unit square"""
    ok, worst = True, 0.0
    h = 1.0 / m
    pts = [(k + 0.5) * h for k in range(m)]
    for (i, j, n), val in J.items():
        acc = 0.0
        for a_ in pts:
            uu = 1.0 / a_
            for b_ in pts:
                vv_ = 1.0 / b_
                acc += uu**i * vv_**j * ((1 + uu + vv_) ** -n - (uu + vv_) ** -n) * uu * uu * vv_ * vv_
        num = acc * h * h
        err = abs(num - float(val.subs(ell, math.log(1.5))))
        worst = max(worst, err)
        ok = ok and err < 2e-3
    return ok, worst


def local_part(N, order):
    """the local part of one ordering, units 1/(16 pi^2)"""
    X, Y, _ = order
    P1 = PEXT[X]; P2 = [x_ + y_ for x_, y_ in zip(PEXT[X], PEXT[Y])]
    beta = [t * x_ + s * y_ for x_, y_ in zip(P1, P2)]
    gamma = t * sum(x_**2 for x_ in P1) + s * sum(y_**2 for y_ in P2)
    Np = sp.Poly(sp.expand(N), *q)
    part = lambda k: sum(cf * sp.prod([qq**e for qq, e in zip(q, mon)]) for mon, cf in Np.terms() if sum(mon) == k)
    N2, N1, N0 = part(2), part(1), part(0)
    trN2 = sum(sp.Poly(N2, *q).coeff_monomial(qq**2) for qq in q) if N2 != 0 else 0
    sub = dict(zip(q, beta))
    expr = (trN2 * u / 2) * (sum(w_**2 for w_ in beta) * u - gamma) \
        + (sp.sympify(N2).subs(sub) if N2 != 0 else 0) * u**2 \
        - (sp.sympify(N1).subs(sub) if N1 != 0 else 0) * u + N0
    expr = sp.expand(expr * u**2)
    if expr == 0:
        return sp.Integer(0)
    total = 0
    for mon, cf in sp.Poly(expr, t, s, u).terms():
        total += cf * J[(int(mon[0]), int(mon[1]), int(mon[2]))]
    return sp.expand(total)


# momenta in holomorphic (v) and antiholomorphic (w) components, q^2 = w.v
wB, vB = sp.symbols("wB1 wB2"), sp.symbols("vB1 vB2")
wC, vC = sp.symbols("wC1 wC2"), sp.symbols("vC1 vC2")
def to_wv(p, w, v):
    return {p[2]: -(w[0] + v[0]) / 2, p[3]: (w[0] - v[0]) / (2 * sp.I), p[0]: -(w[1] + v[1]) / 2, p[1]: sp.I * (w[1] - v[1]) / 2}
SUB = {}; SUB.update(to_wv(b, wB, vB)); SUB.update(to_wv(c, wC, vC))
EPSV = vB[0] * vC[1] - vB[1] * vC[0]
cB, cC = sp.symbols("cB cC")
# restriction to holomorphic backgrounds (the map rho of the article on linear coordinates):
#   c -> c,   lamb_1 -> (i/2) v_2 c,   lamb_2 -> -(i/2) v_1 c
RHO = {BG0 + 1: 1, BG0 + 2: sp.I * vB[1] / 2, BG0 + 3: -sp.I * vB[0] / 2,
       BG0 + 4: 1, BG0 + 5: sp.I * vC[1] / 2, BG0 + 6: -sp.I * vC[0] / 2}


def main():
    wheels = pickle.load(open(os.path.join(OUT, "wheels.pkl"), "rb"))
    log = {}
    okJ, worst = check_J()
    log["closed forms of the six elementary integrals confirmed numerically"] = [bool(okJ), f"largest deviation {worst:.1e}"]
    cyc = [("A", "B", "C"), ("B", "C", "A"), ("C", "A", "B")]
    val = {}                                                   # (side, op, order) -> {mono: integrated}
    for (side, op, order), W in wheels.items():
        val[(side, op, order)] = {mono: local_part(N, order) for mono, N in W.items()}
    theta, halves_equal = {}, True
    for side in ("phys", "hol"):
        for op in ("phib psi1", "phib Fb+"):
            acc = {True: {}, False: {}}
            for order in itertools.permutations("ABC"):
                for mono, v_ in val[(side, op, order)].items():
                    d_ = acc[order in cyc]
                    d_[mono] = sp.expand(d_.get(mono, 0) + v_)
            keys = set(acc[True]) | set(acc[False])
            halves_equal = halves_equal and all(sp.expand(acc[True].get(k, 0) - acc[False].get(k, 0)) == 0 for k in keys)
            theta[(side, op)] = {k: v_ for k, v_ in acc[True].items() if v_ != 0}     # the defect: cyclic orderings
    log["cyclic orderings = reversed orderings (every component, both sides)"] = bool(halves_equal)

    def show(d_):
        out = {}
        for mono, v_ in sorted(d_.items()):
            legs = " ".join(NAME[g] for g in mono if g != ETA)
            out[legs] = str(sp.factor(sp.expand(v_.subs(SUB, simultaneous=True))))
        return out

    def restricted(d_):
        tot = 0
        for mono, v_ in d_.items():
            f = 1
            for g in mono:
                if g != ETA:
                    f *= RHO[g]
            tot += sp.expand(v_.subs(SUB, simultaneous=True)) * f
        return sp.expand(tot)

    for side in ("phys", "hol"):
        for op in ("phib psi1", "phib Fb+"):
            th = theta[(side, op)]
            log[f"{side} | O = {op}: components of the defect, coefficient of eta x legs, units 1/(16 pi^2)"] = show(th)
            r = restricted(th)
            log[f"{side} | O = {op}: restricted to holomorphic backgrounds, coefficient of eta c(B) c(C)"] = str(sp.factor(r))
            log[f"{side} | O = {op}: ratio to eps(v_B, v_C)"] = str(sp.simplify(r / EPSV))
    tot = {side: sp.expand(restricted(theta[(side, "phib psi1")]) + restricted(theta[(side, "phib Fb+")])) for side in ("phys", "hol")}
    for side in ("phys", "hol"):
        log[f"{side} | O = phib (psi1 + Fb+): restricted defect / eps(v_B, v_C)"] = str(sp.simplify(tot[side] / EPSV))
    log["phys - hol"] = str(sp.simplify(tot["phys"] - tot["hol"]))
    # prediction of the transfer:  Q_1(phib psi1) = (1/8 pi^2) eps^{ab} lamb_a lamb_b,
    # defect = - eta Q_1(O);  polarised on the legs B, C and restricted:
    lB = [sp.I * vB[1] / 2, -sp.I * vB[0] / 2]; lC = [sp.I * vC[1] / 2, -sp.I * vC[0] / 2]
    pred = sp.expand(-2 * 2 * (lB[0] * lC[1] - lB[1] * lC[0]))      # units 1/(16 pi^2): (1/8 pi^2) = 2/(16 pi^2), polarisation 2
    log["prediction of the transfer (g^2/8 pi^2) eps lamb lamb, restricted, / eps(v_B, v_C)"] = str(sp.simplify(pred / EPSV))
    log["direct physical computation / prediction"] = str(sp.simplify(tot["phys"] / pred))
    pickle.dump({k: {m_: str(v_) for m_, v_ in d_.items()} for k, d_ in theta.items()}, open(os.path.join(OUT, "theta.pkl"), "wb"))
    for k, v_ in log.items():
        print(k, ":", v_)
    json.dump(log, open(os.path.join(OUT, "integrate_direct.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
