"""Stage 2: exact verification of every operator identity used in the proof of
'twist = specialization', on the actual two-mode free complexes.

Identities between differential operators of order <= 2 are tested on ALL
monomials of degree <= 2, which determines such an operator completely.
Composite statements involving exp(hbar d_P) are tested on random quartics.
"""
import json, random, time
from fractions import Fraction as Fr
from setup2 import *

random.seed(20261119)
MOM = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7))
QSQ = sum(x * x for x in MOM)
KL, KLP = Fr(3, 5), Fr(2, 7)              # kappa_L = exp(-L q^2) > kappa_L' , L < L'
CL, CLLP = (1 - KL) / QSQ, (KL - KLP) / QSQ
HB = Fr(1, 3)
log = {}


def build(name, gauge="susy"):
    sym = symbolic(name, gauge)
    modes = [MOM, neg(MOM)]
    S, idx = mode_space(sym, modes)
    n = sym["n"]
    T = {k: lift(sym, k, modes, idx) for k in ("Mbv", "Ms", "G")}
    # free action and the quadratic twist generator q as polynomials
    def action(xi):
        m, pos, sub = free_action(sym, MOM, idx, xi)
        out = {}
        for (i, j), c in m.S.items():
            cv = sp.nsimplify(sp.sympify(c).subs(sub))
            if cv == 0:
                continue
            a, b = pos[i], pos[j]
            if a == b:
                mono, s = (a, a), 1
            else:
                s, mono = S.mmul((a,), (b,))
            out[mono] = out.get(mono, gq(0)) + gq(sp.expand(cv)) * s
        return S.clean(out)
    Sbv = action((0, 0)); q = S.sub(action((1, 0)), Sbv)
    return sym, S, T, Sbv, q


def compose_cols(S, A, B):
    """matrix product A*B for column-wise dicts"""
    out = {}
    for j, col in B.items():
        acc = {}
        for k, c in col.items():
            for i, a in A.get(k, {}).items():
                acc[i] = acc.get(i, gq(0)) + a * c
        acc = {i: v for i, v in acc.items() if v}
        if acc:
            out[j] = acc
    return out


def affine(S, c, T):
    """column-wise matrix 1 + c*T on all generators"""
    out = {g: {g: gq(1)} for g in range(S.n)}
    for j, col in T.items():
        for i, v in col.items():
            out[j][i] = out[j].get(i, gq(0)) + gq(c) * v
        out[j] = {i: v for i, v in out[j].items() if v}
    return out


def run(name, gauge="susy"):
    t0 = time.time()
    sym, S, T, Sbv, q = build(name, gauge)
    r = {}
    Qbv = S.derivation(T["Mbv"], 1)
    Qs = S.derivation(T["Ms"], 1)
    DG = S.derivation(T["G"], 1)
    GMs = compose_cols(S, T["G"], T["Ms"])
    one = lambda g: {(g,): gq(1)}
    zero = lambda p: not p

    # ---- conventions: Laplacian sign such that (S_free, z) reproduces stage-1 matrices
    for sgn in (1, -1):
        Delta0 = S.laplacian(sgn); br = S.bracket(Delta0)
        if all(zero(S.sub(br(Sbv, one(g)), Qbv(one(g)))) for g in range(S.n)):
            break
    else:
        raise AssertionError("no Laplacian sign reproduces the stage-1 differential")
    r["Laplacian sign convention"] = sgn
    r["(q, z) = Q_s z on all generators"] = all(zero(S.sub(br(q, one(g)), Qs(one(g)))) for g in range(S.n))

    dG0 = lambda p: S.scale(Fr(-1, 2), S.add(DG(Delta0(p)), Delta0(DG(p))))
    monos = [{m: gq(1)} for m in S.monomials(2)]
    # fix the sign of the contraction operator by [Q_BV, d_G] = q^2 Delta_0
    comm = lambda p, d: S.sub(Qbv(d(p)), d(Qbv(p)))
    for sg in (1, -1):
        dG = (lambda p, sg=sg: S.scale(sg, dG0(p)))
        if all(zero(S.sub(comm(p, dG), S.scale(QSQ, Delta0(p)))) for p in monos):
            break
    else:
        raise AssertionError("[Q_BV, d_G] != q^2 Delta_0")
    r["[Q_BV, d_P] = Delta_L - Delta_L'   (all monomials deg<=2)"] = True
    r["sign s in d_P = s * (-1/2){G C, Delta_0}"] = sg
    dP = lambda p: S.scale(CLLP, dG(p))            # propagator P(L,L')
    DL = lambda p, k=KL: S.add(Qbv(p), S.scale(HB * k, Delta0(p)))

    allm = lambda f: all(zero(f(p)) for p in monos)
    r["Q_BV^2 = 0, Delta^2 = 0, [Q_BV,Delta] = 0"] = allm(lambda p: Qbv(Qbv(p))) and allm(lambda p: Delta0(Delta0(p))) \
        and allm(lambda p: S.add(Qbv(Delta0(p)), Delta0(Qbv(p))))
    # ---- Lemma 1: the generator q
    r["Q_BV q = 0"] = zero(Qbv(q))
    r["(q,q) = 0"] = zero(br(q, q))
    r["Delta q = 0"] = zero(Delta0(q))
    r["d_P q = 0"] = zero(dP(q))
    # ---- Lemma 2: Wick identity
    Bder = S.derivation({j: {i: v * CLLP for i, v in col.items()} for j, col in GMs.items()}, 0)
    wick = lambda p: S.sub(S.sub(dP(S.mul(q, p)), S.mul(q, dP(p))), Bder(p))
    r["[d_P, q] = B_P, B_P = C_{L,L'} G Q_s as a derivation"] = allm(wick)
    r["[d_P, B_P] = 0"] = allm(lambda p: S.sub(dP(Bder(p)), Bder(dP(p))))
    r["B_P q = 0"] = zero(Bder(q))
    r["(G Q_s)^2 = 0"] = not compose_cols(S, GMs, GMs)
    # ---- Lemma 3: conjugated QME operator and the dressing
    r["[D_L, q] = hbar kappa_L Q_s"] = allm(lambda p: S.sub(S.sub(DL(S.mul(q, p)), S.mul(q, DL(p))), S.scale(HB * KL, Qs(p))))
    Ups = S.automorphism(affine(S, -CL, GMs))          # Upsilon_L : z -> (1 - C_L G Q_s) z
    UpsP = S.automorphism(affine(S, -(CL + CLLP), GMs))  # Upsilon_L'
    eB = S.automorphism(affine(S, CLLP, GMs))          # exp(B_P)
    r["Upsilon_L (Q_BV + kappa_L Q_s) = (Q_BV + Q_s) Upsilon_L"] = allm(
        lambda p: S.sub(Ups(S.add(Qbv(p), S.scale(KL, Qs(p)))), S.add(Qbv(Ups(p)), Qs(Ups(p)))))
    r["Upsilon_L commutes with Delta"] = allm(lambda p: S.sub(Ups(Delta0(p)), Delta0(Ups(p))))
    r["Upsilon_L commutes with d_P"] = allm(lambda p: S.sub(Ups(dP(p)), dP(Ups(p))))
    r["Upsilon_L' exp(B_P) = Upsilon_L"] = allm(lambda p: S.sub(UpsP(eB(p)), Ups(p)))

    # ---- composite statements on random quartics
    gens = list(range(S.n))
    def rnd(deg, terms):
        out = {}
        while len(out) < terms:
            m = ()
            for g in sorted(random.sample(gens, deg)):
                m += (g,)
            out[m] = GQ(Fr(random.randint(-5, 5), random.randint(1, 4)), Fr(random.randint(-5, 5), random.randint(1, 4)))
        return S.clean(out)
    def expdP(p):
        out, term, k = dict(p), p, 1
        while term:
            term = S.scale(HB / k, dP(term)); out = S.add(out, term); k += 1
        return out
    ok_series = ok_rg = ok_qme = True
    for trial in range(6):
        F = S.add(rnd(4, 5), rnd(3, 5), rnd(2, 4))
        # exp(hbar d_P)(e^{t q/hbar} F) = e^{t q/hbar} exp(t B_P) exp(hbar d_P) F  at orders t and t^2
        W = expdP(F)
        lhs1 = expdP(S.scale(1 / HB, S.mul(q, F)))
        rhs1 = S.add(S.scale(1 / HB, S.mul(q, W)), Bder(W))
        q2 = S.mul(q, q)
        lhs2 = expdP(S.scale(1 / (2 * HB * HB), S.mul(q2, F)))
        rhs2 = S.add(S.scale(1 / (2 * HB * HB), S.mul(q2, W)), S.scale(1 / HB, S.mul(q, Bder(W))),
                     S.scale(Fr(1, 2), Bder(Bder(W))))
        ok_series = ok_series and zero(S.sub(lhs1, rhs1)) and zero(S.sub(lhs2, rhs2))
        # a solution of the scale-L equation in the hatted picture, flowed to L'
        hatD = lambda p, k: S.add(Qbv(p), S.scale(k, Qs(p)), S.scale(HB * k, Delta0(p)))
        Zh = hatD(F, KL)
        assert zero(hatD(Zh, KL))
        ZhP = eB(expdP(Zh))                                   # hatted RG flow
        ok_qme = ok_qme and zero(hatD(ZhP, KLP))
        twD = lambda p, k: S.add(Qbv(p), Qs(p), S.scale(HB * k, Delta0(p)))
        Ztw, ZtwP = Ups(Zh), UpsP(ZhP)
        ok_qme = ok_qme and zero(twD(Ztw, KL)) and zero(twD(ZtwP, KLP))
        ok_rg = ok_rg and zero(S.sub(ZtwP, expdP(Ztw)))
    r["Wick exponential identity to second order in q (random quartics)"] = ok_series
    r["twisted family obeys the twisted QME at L and L' (random)"] = ok_qme
    r["twisted family obeys the ordinary RG flow (random)"] = ok_rg
    lab = f"{name} [{gauge}]"
    log[lab] = r
    print(f"\n== {lab}: {S.n} generators, {len(monos)} test monomials  ({time.time()-t0:.1f}s)")
    for k, v in r.items():
        print(f"   {k:66s} {v}")
    return r


if __name__ == "__main__":
    run("chiral")
    run("vector")
    try:
        run("vector", gauge="lorenz")     # negative control: ordinary Lorenz-Feynman gauge
    except AssertionError as e:
        print("lorenz control raised:", e)
    json.dump(log, open("check_ops.json", "w"), indent=1)
