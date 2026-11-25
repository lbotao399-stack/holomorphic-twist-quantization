"""Stage 5: the symmetric, marginal, translation-invariant deformation complex
of holomorphic BF theory on C^2, in degrees -1, 0 and (partly) 1, by exact
linear algebra on colour-ordered momentum modes.

Cochains are local functionals on the holomorphic fields, realised as
restrictions R(...) of functionals of the original fields.  The differential
is the bracket with the reduced action of stage 4.  A functional of arity n is
recorded by its arity <= 3 part on a three-point mode set and the arity-4 part
of its differential on the colour-ordered sector of a four-point mode set.
"""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "stage4"))
from sym import *
from setup3 import split_data, lift as lift3, neg, full
from check_sym import solve_cubic, only, CUBIC
OUT = os.path.dirname(os.path.abspath(__file__))     # 'HERE' is re-exported by the stage-4 modules

EPS4 = {}
import itertools
for perm in itertools.permutations(range(4)):
    sgn = 1
    for i in range(4):
        for j in range(i + 1, 4):
            if perm[i] > perm[j]:
                sgn = -sgn
    EPS4[perm] = sgn


class Sector:
    """a mode set with the reduced holomorphic action and the restriction map"""

    def __init__(self, colour, d):
        self.md = Modes(colour, N, PAR, NF)
        S = self.S = self.md.S
        S2, T, Tq, Psi = structures(self.md)
        x = solve_cubic(S, S2, T)
        S3 = S.add(*[S.scale(v, T[k]) for v, k in zip(x, CUBIC)])
        self.R = S.automorphism(full(S, lift3(d, "Pi", self.md.modes, self.md.idx)))
        self.S2h = self.R(gauge_fix(S, S2, Psi))
        self.S3h = self.R(gauge_fix(S, S3, Psi))

    def candidates(self):
        """named functionals of the original fields (before restriction)"""
        md, S = self.md, self.S
        F_ = md.field
        tr = lambda A: trace(S, A)
        V = [F_(mu) for mu in range(4)]
        lam2, c = F_(5), F_(9)
        Vs = [F_(NF + mu) for mu in range(4)]
        lam2s, cs = F_(NF + 5), F_(NF + 9)
        f = [[V[nu].d(mu) - V[mu].d(nu) for nu in range(4)] for mu in range(4)]
        dV = V[0].d(0) + V[1].d(1) + V[2].d(2) + V[3].d(3)
        s02 = lambda mu, nu: SIG2[mu][nu][1][0]            # (0,2) projector, as in F^{0,2}
        add = S.add
        out = {}
        # ---- degree -1
        out["N_c"] = tr(cs * c)
        out["N_1"] = add(*[tr(Vs[mu] * V[mu]) for mu in range(4)])
        out["N_2"] = tr(lam2s * lam2)
        # ---- degree 0
        out["Q1"] = add(*[tr(s02(mu, nu) * (lam2s * f[mu][nu])) for mu in range(4) for nu in range(4) if s02(mu, nu)])
        out["Q2"] = add(*[tr(Vs[mu] * c.d(mu)) for mu in range(4)])
        out["Q3"] = tr(dV * dV)
        out["K1"] = tr(cs * (c * c))
        out["K2a"] = add(*[tr(Vs[mu] * (V[mu] * c)) for mu in range(4)])
        out["K2b"] = add(*[tr(Vs[mu] * (c * V[mu])) for mu in range(4)])
        out["K3"] = add(*[tr(s02(mu, nu) * (lam2s * (V[mu] * V[nu]))) for mu in range(4) for nu in range(4) if s02(mu, nu)])
        out["K4a"] = tr(lam2s * (c * lam2))
        out["K4b"] = tr(lam2s * (lam2 * c))
        # ---- degree 1, no B leg
        acc = {}
        for perm, sg in EPS4.items():
            mu, nu, rho, si = perm
            acc = add(acc, tr(sg * (c * (V[nu].d(mu) * V[si].d(rho)))))
        out["A_eps"] = acc                                   # eps tr(c dV dV)
        out["T1"] = tr(c * (dV * dV))
        out["T2"] = add(*[tr(c * (V[nu].d(mu) * V[mu].d(nu))) for mu in range(4) for nu in range(4)])
        out["T3a"] = add(*[tr(c * (dV.d(mu) * V[mu])) for mu in range(4)])
        out["T3b"] = add(*[tr(c * (V[mu] * dV.d(mu))) for mu in range(4)])
        lap = lambda X: X.d(0).d(0) + X.d(1).d(1) + X.d(2).d(2) + X.d(3).d(3)
        out["G1"] = tr(c * lap(dV))
        k = 0
        for name, a, b in (("20", 0, 1), ("om", 0, 0), ("02", 1, 0)):
            ten = lambda mu, nu: SIG2[mu][nu][a][b]
            def e(build):
                acc = {}
                for mu in range(4):
                    for nu in range(4):
                        if ten(mu, nu):
                            acc = add(acc, tr(ten(mu, nu) * build(mu, nu)))
                return acc
            out[f"E_{name}_1"] = e(lambda mu, nu: c * (c.d(mu) * lam2.d(nu)))
            out[f"E_{name}_2"] = e(lambda mu, nu: c * (lam2.d(nu) * c.d(mu)))
            out[f"E_{name}_3"] = e(lambda mu, nu: c.d(mu) * (c.d(nu) * lam2))
        return {k_: self.R(v) for k_, v in out.items()}


def vec(sec3, sec4, ext, X3, X4):
    """coordinates of the differential of a functional: (arity<=3 on set 3) + (arity 4 on set 4)"""
    S3_, S4_ = sec3.S, sec4.S
    d3 = bracket(S3_, S3_.add(sec3.S2h, sec3.S3h), X3)
    out = {("3", m): cf for m, cf in d3.items() if len(m) <= 3}
    X4c = {m: cf for m, cf in X4.items() if len(m) == 3}
    if X4c:
        d4 = only(sec4.md, bracket(S4_, sec4.S3h, X4c), ext)
        out.update({("4", m): cf for m, cf in d4.items()})
    return out


def rank(vs):
    vs = [v for v in vs]
    return len(vs) - len(nullspace(vs)) if vs else 0


def main():
    t0 = time.time()
    d = split_data("vector")
    P, K = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7)), (Fr(2, 3), Fr(-1, 4), Fr(3, 5), Fr(1, 7))
    Lm = tuple(a + b for a, b in zip(P, K))
    col3 = {P: (1, 2), K: (2, 3), neg(Lm): (3, 1), neg(P): (2, 1), neg(K): (3, 2), Lm: (1, 3)}
    Q3_ = (Fr(1, 4), Fr(-2, 3), Fr(3, 7), Fr(1, 5))
    P4 = tuple(-(a + b + c) for a, b, c in zip(P, K, Q3_))
    s = tuple(a + b for a, b in zip(P, K)); t = tuple(a + b for a, b in zip(K, Q3_))
    col4 = {P: (1, 2), K: (2, 3), Q3_: (3, 4), P4: (4, 1), s: (1, 3), t: (2, 4)}
    col4.update({neg(m): (j, i) for m, (i, j) in list(col4.items())})
    ext = [P, K, Q3_, P4]
    sec3, sec4 = Sector(col3, d), Sector(col4, d)
    c3, c4 = sec3.candidates(), sec4.candidates()
    as3 = lambda X: {("3", m): cf for m, cf in X.items()}
    r = {}

    Cm1 = ["N_c", "N_1", "N_2"]
    C0 = ["Q1", "Q2", "Q3", "K1", "K2a", "K2b", "K3", "K4a", "K4b"]
    dvec = {k: vec(sec3, sec4, ext, c3[k], c4[k]) for k in c3}

    r["dim C^-1, C^0 (independent functionals)"] = f"{rank([as3(c3[k]) for k in Cm1])}, {rank([as3(c3[k]) for k in C0])}"
    r["differential of C^-1 lands in the span of the C^0 basis"] = (
        rank([as3(c3[k]) for k in C0] + [{kk: v for kk, v in dvec[k].items() if kk[0] == "3"} for k in Cm1])
        == rank([as3(c3[k]) for k in C0]))
    im_m1 = rank([dvec[k] for k in Cm1])
    ker0 = len(C0) - rank([dvec[k] for k in C0])
    r["rank of d on C^-1"] = im_m1
    r["dim ker d on C^0"] = ker0
    r["dim H^-1"] = len(Cm1) - im_m1
    r["dim H^0"] = ker0 - im_m1
    r["control: with N_2 removed from C^-1, dim H^0 would be"] = ker0 - rank([dvec[k] for k in ("N_c", "N_1")])
    # the reduced action itself: closed? exact?
    Shol = sec3.S.add(sec3.S2h, sec3.S3h)
    r["reduced action lies in the span of the C^0 basis"] = (
        rank([as3(c3[k]) for k in C0] + [as3(Shol)]) == rank([as3(c3[k]) for k in C0]))
    dS = vec(sec3, sec4, ext, Shol, sec4.S3h)
    r["reduced action is closed"] = not dS
    exact_span = [{kk: v for kk, v in dvec[k].items() if kk[0] == "3"} for k in Cm1]
    r["reduced action is exact"] = rank(exact_span + [as3(Shol)]) == rank(exact_span)
    ns = nullspace([dvec[k] for k in C0])
    r["kernel of d on C^0 (coefficients on Q1,Q2,Q3,K1,K2a,K2b,K3,K4a,K4b)"] = [[repr(v) for v in x] for x in ns]

    # ---- degree 1 without B legs: closed classes and the anomaly
    C1 = [k for k in c3 if k not in Cm1 + C0]
    C1 = [k for k in C1 if c3[k]]
    basis1 = []
    for k in C1:                                    # pick a maximal independent subset
        if rank([as3(c3[j]) for j in basis1 + [k]]) > len(basis1):
            basis1.append(k)
    r["independent B-free degree-1 functionals"] = basis1
    ns1 = nullspace([dvec[k] for k in basis1])
    r["dim of closed B-free degree-1 functionals"] = len(ns1)
    r["closed combinations (coefficients on the list above)"] = [[repr(v) for v in x] for x in ns1]
    closed_fun = [as3(sec3.S.add(*[sec3.S.scale(v, c3[k]) for v, k in zip(x, basis1) if v])) for x in ns1]
    dQ3 = {kk: v for kk, v in dvec["Q3"].items() if kk[0] == "3"}
    r["d Q3 lies in the closed span"] = rank(closed_fun + [dQ3]) == rank(closed_fun) if closed_fun else False
    r["dim H^1 without B legs"] = len(ns1) - rank([dQ3])
    r["A_eps alone is closed"] = not dvec["A_eps"]
    if "A_eps" in basis1:
        ia = basis1.index("A_eps")
        r["a closed combination contains A_eps with nonzero coefficient"] = any(bool(x[ia]) for x in ns1)
    for k_, v in r.items():
        print(f"   {k_:66s} {v}")
    json.dump(r, open(os.path.join(OUT, "check_def.json"), "w"), indent=1)
    print(f"\n{time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
