"""Stage 3: exact verification of the operator identities behind the
ultralocal pushforward, on the two-mode split complexes.

Split gauge: G_split = G_H + q^2 h', with G_H = dbar^* on the minimal part and
h' the constant contracting homotopy of the acyclic part.  R is restriction to
the holomorphic fields (the algebra map induced by the projector Pi).
"""
import json, random, time
from setup3 import *

random.seed(20261119)
MOM = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7))
Q2 = qsq(MOM)
KL, KLP, HB = Fr(3, 5), Fr(2, 7), Fr(1, 3)
log = {}


def run(name):
    t0 = time.time()
    d = split_data(name)
    modes = [MOM, neg(MOM)]
    S, idx = mode_space(d, modes)
    L = lambda key: lift(d, key, modes, idx)
    Qtw = S.derivation(L("M_tw"), 1)
    Dh, DGH = S.derivation(L("hp"), 1), S.derivation(L("GH"), 1)
    NH = S.derivation(L("Pi"), 0)
    R = S.automorphism(full(S, L("Pi")))
    D0 = S.laplacian(1)
    con = lambda D: (lambda p: S.scale(Fr(-1, 2), S.add(D(D0(p)), D0(D(p)))))
    dh, dGH = con(Dh), con(DGH)
    DH = lambda p: S.scale(Fr(-1, 2), S.sub(NH(D0(p)), D0(NH(p))))     # minimal part of Delta_0
    DA = lambda p: S.sub(D0(p), DH(p))
    monos = [{m: gq(1)} for m in S.monomials(2)]
    allm = lambda f: all(not f(p) for p in monos)
    com = lambda A, B: (lambda p: S.sub(A(B(p)), B(A(p))))
    r = {}
    r["Q_tw^2 = 0"] = allm(lambda p: Qtw(Qtw(p)))
    r["[Q_tw, d_h'] = Delta^A   (acyclic part of the BV Laplacian)"] = allm(lambda p: S.sub(com(Qtw, dh)(p), DA(p)))
    r["[Q_tw, d_GH] = q^2 Delta^H"] = allm(lambda p: S.sub(com(Qtw, dGH)(p), S.scale(Q2, DH(p))))
    r["R Q_tw = Q_tw R"] = allm(lambda p: S.sub(R(Qtw(p)), Qtw(R(p))))
    r["R Delta^H = Delta^H R = Delta_0 R"] = allm(lambda p: S.sub(R(DH(p)), DH(R(p)))) and allm(lambda p: S.sub(DH(R(p)), D0(R(p))))
    r["R d_GH = d_GH R"] = allm(lambda p: S.sub(R(dGH(p)), dGH(R(p))))
    r["R d_h' R = 0   (no acyclic contraction between holomorphic legs)"] = allm(lambda p: R(dh(R(p))))

    gens = list(range(S.n))
    def rnd(deg, terms):
        out = {}
        while len(out) < terms:
            mono = tuple(sorted(random.sample(gens, deg)))
            out[mono] = GQ(Fr(random.randint(-5, 5), random.randint(1, 4)), Fr(random.randint(-5, 5), random.randint(1, 4)))
        return S.clean(out)
    def expo(op, c, p):
        out, term, k = dict(p), p, 1
        while term:
            term = S.scale(gq(c) * Fr(1, k), op(term)); out = S.add(out, term); k += 1
        return out
    ok_comm = ok_qme = ok_rg = ok_flow = True
    for trial in range(6):
        F = S.add(rnd(4, 6), rnd(3, 5), rnd(2, 4))
        ok_comm = ok_comm and not com(dh, dGH)(F) and not com(dh, DH)(F) and not com(dGH, DA)(F)
        DL = lambda p, k: S.add(Qtw(p), S.scale(HB * k, D0(p)))
        Z = DL(F, KL)                                               # closed at scale L
        c = HB * (KL - KLP) / Q2
        Zp = expo(dh, c * Q2, expo(dGH, c, Z))                      # flow L -> L' in the split gauge
        ok_flow = ok_flow and not DL(Z, KL) and not DL(Zp, KLP)
        Zh = R(expo(dh, HB * KL, Z))                                # pushforward at L
        Zhp = R(expo(dh, HB * KLP, Zp))                             # pushforward at L'
        DLH = lambda p, k: S.add(Qtw(p), S.scale(HB * k, DH(p)))
        ok_qme = ok_qme and not DLH(Zh, KL) and not DLH(Zhp, KLP)
        ok_rg = ok_rg and not S.sub(Zhp, expo(dGH, c, Zh))
    r["d_h', d_GH, Delta^H, Delta^A commute as needed (random quartics)"] = ok_comm
    r["split-gauge flow preserves the QME (random)"] = ok_flow
    r["pushed-forward family obeys the holomorphic QME at L and L' (random)"] = ok_qme
    r["pushed-forward family obeys the holomorphic RG flow (random)"] = ok_rg
    log[name] = r
    print(f"\n== {name}: {S.n} generators, {len(monos)} test monomials  ({time.time()-t0:.1f}s)")
    for k, v in r.items():
        print(f"   {k:70s} {v}")


if __name__ == "__main__":
    run("chiral")
    run("vector")
    json.dump(log, open("check_push.json", "w"), indent=1)
