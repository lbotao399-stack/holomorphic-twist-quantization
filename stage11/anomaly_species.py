"""Stage 11: the three-vertex wheel of stage 10 (legs c, A_k, A_l), resolved by the species
running in the loop.

stage10/anomaly_check.py summed over everything that propagates: the gauge multiplet and
the two matter flavours of the stage-10 setup.  Here the vertices are filtered by the
species of their internal legs, so that the contribution of ONE flavour and ONE orientation
of the loop is isolated.  Method as in stage 10: exact fit of the numerator in the
holomorphic loop momentum, Gaussian mean, the three regions of the simplex.
"""
import sys, os, json, pickle, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "stage10"))
sys.path.insert(0, os.path.join(HERE, "..", "stage9"))
from anomaly_check import *          # Setup, Theory, K1S, P1, P2, solve6, elem, vv, eps_v, gq, GQ, Fr
HERE = os.path.dirname(os.path.abspath(__file__))     # the star import rebinds HERE

SPECIES = ("gauge", "flavour 0", "flavour 1")


def numerators(k1, T):
    su = Setup(k1, P1, P2, T, sides="L")
    h, S, md, N = su.h, su.h.S, su.h.md, su.N
    n = md.n
    blocks = {"gauge": set(range(0, 4)) | set(range(N, N + 4)),
              "flavour 0": set(range(4, 8)) | set(range(N + 4, N + 8)),
              "flavour 1": set(range(8, 12)) | set(range(N + 8, N + 12))}
    I0, I1, I2 = su.restrict(["e3", "e1", "x0"]), su.restrict(["e1", "e2", "x1"]), su.restrict(["e2", "e3", "x2"])
    has = lambda pol, gens: {m: cf for m, cf in pol.items() if any(g in m for g in gens)}
    I0 = has(I0, [md.gen(0, su.p[0])])
    I1 = has(I1, [md.gen(1, su.p[1]), md.gen(2, su.p[1])])
    I2 = has(I2, [md.gen(1, su.p[2]), md.gen(2, su.p[2])])
    internal = lambda pol, blk: {m: cf for m, cf in pol.items()
                                 if all((g % n) in blk for g in m if su.cls[g // n][0] == "e")}
    ext_only = lambda pol: {m: cf for m, cf in pol.items() if all(su.cls[g // n][0] == "x" for g in m)}
    ops = {e: su.edge_ops(e) for e in (1, 2, 3)}
    out = {}
    for sp_ in SPECIES:
        blk = blocks[sp_]
        prod = S.mul(S.mul(internal(I0, blk), internal(I1, blk)), internal(I2, blk))
        for c_, (a_, b_) in {1: (2, 3), 2: (3, 1), 3: (1, 2)}.items():
            Wc = ext_only(ops[c_][0](ops[a_][1](ops[b_][1](prod)))) if prod else {}
            for kk in (1, 2):
                for ll in (1, 2):
                    mono = tuple(sorted((md.gen(0, su.p[0]), md.gen(kk, su.p[1]), md.gen(ll, su.p[2]))))
                    out[(sp_, c_, kk, ll)] = Wc.get(mono, gq(0))
    return out


if __name__ == "__main__":
    t0 = time.time()
    cache = os.path.join(HERE, "anomaly_species.pkl")
    if os.path.exists(cache):
        data = pickle.load(open(cache, "rb"))
    else:
        T = Theory(1, "adjoint")
        data = []
        for k1 in K1S:
            d = numerators(k1, T)
            data.append({k_: (v.re, v.im) for k_, v in d.items()})
            print(f"sample {len(data)} of {len(K1S)} ({time.time() - t0:.0f}s)", flush=True)
        pickle.dump(data, open(cache, "wb"))
    data = [{k_: GQ(*v) for k_, v in d.items()} for d in data]
    vals = [(vv(k1, 0), vv(k1, 1)) for k1 in K1S]
    rows = [[gq(1), x, y, x * x, x * y, y * y] for x, y in vals]
    a1, a2, b1, b2 = vv(P1, 0), vv(P1, 1), vv(P2, 0), vv(P2, 1)
    al1, al2, be1, be2 = a1, a2, a1 + b1, a2 + b2
    ev = eps_v(P1, P2)
    fit_ok, total, placement = True, {}, {}
    for key in data[0]:
        sp_, c_, kk, ll = key
        rhs = [d[key] for d in data]
        c0, c1, c2, c3, c4, c5 = sol = solve6(rows[:6], rhs[:6])
        for r_, b_ in zip(rows[6:], rhs[6:]):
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
        tA, tB = total.get((sp_, kk, ll), (gq(0), gq(0)))
        total[(sp_, kk, ll)] = (tA + A_, tB + B_)
        placement[(sp_, c_, kk, ll)] = (A_ / ev, B_)
    log = {"fit verified on the two spare samples": bool(fit_ok)}
    for sp_ in SPECIES:
        log[f"{sp_}: sum over placements / eps(v(p1),v(p2)), [rational part, coefficient of log(4/3)], units 1/(16 pi^2)"] = {
            f"A_{kk} A_{ll}": [repr(total[(sp_, kk, ll)][0] / ev), repr(total[(sp_, kk, ll)][1])] for kk in (1, 2) for ll in (1, 2)}
        log[f"{sp_}: each placement, legs A_1 A_2 (rational part / eps, log coefficient)"] = [
            [repr(placement[(sp_, c_, 1, 2)][0]), repr(placement[(sp_, c_, 1, 2)][1])] for c_ in (1, 2, 3)]
    tot12 = sum((total[(sp_, 1, 2)][0] for sp_ in SPECIES), gq(0)) / ev
    log["all species, legs A_1 A_2 (the number of stage 10)"] = repr(tot12)
    for k_, v in log.items():
        print(k_, ":", v)
    json.dump(log, open(os.path.join(HERE, "anomaly_species.json"), "w"), indent=1)
