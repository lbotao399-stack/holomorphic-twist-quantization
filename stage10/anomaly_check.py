"""Stage 10: normalisation cross-check against stage 6.

Left-module matter (one orientation of the loop, as for a charged chiral multiplet).
Wheel with three interaction vertices and external legs  c(x0), A_k(x1), A_l(x2):
  1. the numerator of each marked-edge placement is fitted exactly as a polynomial of degree two
     in the holomorphic loop momentum v(k1) (eight samples, six unknowns, two left for verification);
  2. the Gaussian average replaces v(k1) by (x2+x3) v(p1) + x3 v(p2);
  3. the three placements are integrated over their regions of the simplex.
Result, in units 1/(16 pi^2):  N eps^{kl} eps(v(p1), v(p2)) with N = -1.

Reading (corrected in stage 11).  The loop of this script carries everything that propagates in
the stage-10 setup: the gauge multiplet, whose contribution to this colour structure vanishes,
and TWO matter flavours.  So one flavour and one orientation give N = -1/2, each placement of the
marked edge -1/6, the flat-simplex value of Theorem 22 (stage11/anomaly_species.py resolves the
species).  For a charged chiral multiplet the two orientations add to |X_canonical| = 4 X in the
normalisation of stage 6, and the corrected stage-6 total is 4 X (its first version counted the
orderings twice and gave 8 X).  The two factors of two had cancelled in the first comparison.
"""
import sys, os, json
OUT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(OUT, "..", "stage9"))
from wheel import *

P1 = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7))
P2 = (Fr(2, 3), Fr(-1, 4), Fr(3, 5), Fr(1, 7))
K1S = [(Fr(3, 7), Fr(-2, 5), Fr(1, 3), Fr(5, 11)), (Fr(-1, 3), Fr(4, 7), Fr(2, 9), Fr(-3, 5)),
       (Fr(5, 6), Fr(1, 8), Fr(-4, 9), Fr(2, 3)), (Fr(-2, 7), Fr(-3, 4), Fr(1, 6), Fr(7, 9)),
       (Fr(1, 9), Fr(5, 7), Fr(-2, 3), Fr(-1, 4)), (Fr(4, 5), Fr(-1, 7), Fr(3, 8), Fr(1, 2)),
       (Fr(-3, 8), Fr(2, 9), Fr(5, 7), Fr(-1, 6)), (Fr(2, 11), Fr(-5, 9), Fr(-1, 7), Fr(3, 4))]


def numerators(k1, T):
    su = Setup(k1, P1, P2, T, sides="L")
    h, S, md, N = su.h, su.h.S, su.h.md, su.N
    n = md.n
    I0, I1, I2 = su.restrict(["e3", "e1", "x0"]), su.restrict(["e1", "e2", "x1"]), su.restrict(["e2", "e3", "x2"])
    has = lambda pol, gens: {m: cf for m, cf in pol.items() if any(g in m for g in gens)}
    I0 = has(I0, [md.gen(0, su.p[0])])                                  # ghost leg
    I1 = has(I1, [md.gen(1, su.p[1]), md.gen(2, su.p[1])])              # A^{0,1} legs
    I2 = has(I2, [md.gen(1, su.p[2]), md.gen(2, su.p[2])])
    prod = S.mul(S.mul(I0, I1), I2)
    ext_only = lambda pol: {m: cf for m, cf in pol.items() if all(su.cls[g // n][0] == "x" for g in m)}
    ops = {e: su.edge_ops(e) for e in (1, 2, 3)}
    out = {}
    for c_, (a_, b_) in {1: (2, 3), 2: (3, 1), 3: (1, 2)}.items():
        Wc = ext_only(ops[c_][0](ops[a_][1](ops[b_][1](prod))))
        for kk in (1, 2):
            for ll in (1, 2):
                mono = tuple(sorted((md.gen(0, su.p[0]), md.gen(kk, su.p[1]), md.gen(ll, su.p[2]))))
                out[(c_, kk, ll)] = Wc.get(mono, gq(0))
    return out


# elementary integrals  E(i,j,n) = int_0^1 int_0^1 s^i t^j (1+s+t)^(-n) ds dt = alpha + beta log(4/3)
ELEM = {(0, 0, 2): (Fr(0), Fr(1)), (0, 0, 3): (Fr(1, 6), Fr(0)), (1, 0, 3): (Fr(-1, 12), Fr(1, 2)),
        (0, 0, 4): (Fr(11, 108), Fr(0)), (1, 0, 4): (Fr(7, 216), Fr(0)), (2, 0, 4): (Fr(-17, 216), Fr(1, 3)),
        (1, 1, 4): (Fr(-1, 27), Fr(1, 6))}


def elem(i, j, n):
    return ELEM[(max(i, j), min(i, j), n)]


def solve6(rows, rhs):
    """exact Gaussian elimination over the Gaussian rationals"""
    n = len(rows)
    M = [list(r) + [b] for r, b in zip(rows, rhs)]
    for col in range(n):
        piv = next(i for i in range(col, n) if M[i][col])
        M[col], M[piv] = M[piv], M[col]
        inv = gq(1) / M[col][col]
        M[col] = [x * inv for x in M[col]]
        for i in range(n):
            if i != col and M[i][col]:
                f = M[i][col]
                M[i] = [x - f * y for x, y in zip(M[i], M[col])]
    return [M[i][n] for i in range(n)]


if __name__ == "__main__":
    import pickle, time, math
    cache = os.path.join(OUT, "anomaly_numerators.pkl")
    if os.path.exists(cache):
        data = pickle.load(open(cache, "rb"))
    else:
        T = Theory(1, "adjoint")
        data = []
        for k1 in K1S:
            d = numerators(k1, T)
            data.append({k_: (v.re, v.im) for k_, v in d.items()})
        pickle.dump(data, open(cache, "wb"))
    data = [{k_: GQ(*v) for k_, v in d.items()} for d in data]
    # numerical sanity check of the closed forms of the elementary integrals (midpoint rule)
    def num(i, j, n, m=400):
        h = 1.0 / m
        return sum(((a + .5) * h) ** i * ((b + .5) * h) ** j / (1 + (a + b + 1) * h) ** n for a in range(m) for b in range(m)) * h * h
    elem_ok = all(abs(num(*k) - (float(al) + float(be) * math.log(4 / 3))) < 1e-5 for k, (al, be) in ELEM.items())
    vals = [(vv(k1, 0), vv(k1, 1)) for k1 in K1S]
    rows = [[gq(1), x, y, x * x, x * y, y * y] for x, y in vals]
    a1, a2, b1, b2 = vv(P1, 0), vv(P1, 1), vv(P2, 0), vv(P2, 1)
    al1, al2, be1, be2 = a1, a2, a1 + b1, a2 + b2                      # X = al1 x2 + be1 x3,  Y = al2 x2 + be2 x3
    log, fit_ok, total = {}, True, {}
    for (c_, kk, ll) in data[0]:
        rhs = [d[(c_, kk, ll)] for d in data]
        c0, c1, c2, c3, c4, c5 = sol = solve6(rows[:6], rhs[:6])
        for r_, b_ in zip(rows[6:], rhs[6:]):                           # two spare samples
            fit_ok = fit_ok and not (sum((x * y for x, y in zip(r_, sol)), gq(0)) - b_)
        poly = {(0, 0): c0, (1, 0): c1 * al1 + c2 * al2, (0, 1): c1 * be1 + c2 * be2,
                (2, 0): c3 * al1 * al1 + c4 * al1 * al2 + c5 * al2 * al2,
                (1, 1): gq(2) * c3 * al1 * be1 + c4 * (al1 * be2 + al2 * be1) + gq(2) * c5 * al2 * be2,
                (0, 2): c3 * be1 * be1 + c4 * be1 * be2 + c5 * be2 * be2}
        A_, B_ = gq(0), gq(0)
        for (m_, n_), cf in poly.items():
            i, j = {1: (m_, n_), 2: (n_, 0), 3: (0, m_)}[c_]
            al, be = elem(i, j, m_ + n_ + 2)
            A_, B_ = A_ + cf * al, B_ + cf * be
        tA, tB = total.get((kk, ll), (gq(0), gq(0)))
        total[(kk, ll)] = (tA + A_, tB + B_)
        log[f"placement {c_}, legs A_{kk} A_{ll}: rational part, coefficient of log(4/3)"] = [repr(A_), repr(B_)]
    ev = eps_v(P1, P2)
    log["closed forms of the elementary integrals confirmed numerically"] = bool(elem_ok)
    log["fit verified on the two spare samples"] = bool(fit_ok)
    log["sum over placements: [rational part / eps(v(p1),v(p2)), coefficient of log(4/3)], units 1/(16 pi^2)"] = {
        f"A_{kk} A_{ll}": [repr(v[0] / ev), repr(v[1])] for (kk, ll), v in total.items()}
    for k_, v in log.items():
        print(k_, ":", v)
    json.dump(log, open(os.path.join(OUT, "anomaly_check.json"), "w"), indent=1)
