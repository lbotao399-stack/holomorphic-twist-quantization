"""Stage 13: the pushforward for a general parametrix, on the two-mode split complexes.

For a parametrix Phi of the split complex the kernels on the holomorphic and on the acyclic
part are independent.  Mode by mode a translation-invariant Phi is given by two numbers:
    kH = value of the smooth kernel K_Phi on the holomorphic part,
    kA = its value on the acyclic part,
with propagator  P(Phi) = G_H (1 - kH)/q^2 + h' (1 - kA).  The acyclic edge of the pushforward is

    H_Phi = (h' x 1) K_Id - (1 - Pi x Pi) P(Phi) = kA h' ,

and the claims are, for two parametrices Phi, Psi:
    (i)   [Q, d_{H_Phi}] = Delta_Phi - Delta^H_Phi          (so the pushed-forward weight obeys the QME on E_hol)
    (ii)  R exp(d_{H_Phi}) exp(d_{P(Phi) - P(Psi)}) = exp(d_{P^H(Phi) - P^H(Psi)}) R exp(d_{H_Psi})
    (iii) the result depends on Phi only through kH.
The heat kernel is the special case kH = kA = exp(-L q^2).
"""
import sys, os, json, random, time
HERE13 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE13, "..", "stage3"))
from setup3 import *

random.seed(20261120)
MOM = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7))
Q2 = qsq(MOM)
HB = Fr(1, 3)
PHI, PSI, PHI2 = (Fr(3, 5), Fr(2, 9)), (Fr(2, 7), Fr(5, 11)), (Fr(3, 5), Fr(-4, 3))     # (kH, kA); PHI2 has the kH of PHI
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
    DH = lambda p: S.scale(Fr(-1, 2), S.sub(NH(D0(p)), D0(NH(p))))     # holomorphic part of Delta_0
    DA = lambda p: S.sub(D0(p), DH(p))                                  # acyclic part
    lap = lambda k: (lambda p: S.add(S.scale(k[0], DH(p)), S.scale(k[1], DA(p))))     # Delta_Phi
    monos = [{m: gq(1)} for m in S.monomials(2)]
    allm = lambda f: all(not f(p) for p in monos)
    com = lambda A, B: (lambda p: S.sub(A(B(p)), B(A(p))))
    r = {}
    for tag, k in (("Phi", PHI), ("Psi", PSI)):
        H = lambda p, k=k: S.scale(k[1], dh(p))                         # d_{H_Phi}
        r[f"(i) [Q, d_H] = Delta - Delta^H at {tag}"] = allm(
            lambda p: S.sub(com(Qtw, H)(p), S.sub(lap(k)(p), S.scale(k[0], DH(p)))))

    gens = list(range(S.n))
    def rnd(deg, terms):
        out = {}
        while len(out) < terms:
            mono = tuple(sorted(random.sample(gens, deg)))
            out[mono] = GQ(Fr(random.randint(-5, 5), random.randint(1, 4)), Fr(random.randint(-5, 5), random.randint(1, 4)))
        return S.clean(out)
    def expo(op, c, p):
        out, term, n = dict(p), p, 1
        while term:
            term = S.scale(gq(c) * Fr(1, n), op(term)); out = S.add(out, term); n += 1
        return out
    def flow(Z, k_from, k_to):                                          # exp(hbar d_{P(to) - P(from)})
        cH = HB * (k_from[0] - k_to[0]) / Q2
        cA = HB * (k_from[1] - k_to[1])
        return expo(dh, cA, expo(dGH, cH, Z))
    def flowH(Z, k_from, k_to):
        return expo(dGH, HB * (k_from[0] - k_to[0]) / Q2, Z)
    push = lambda Z, k: R(expo(dh, HB * k[1], Z))                       # R exp(hbar d_{H_Phi})
    qme = lambda Z, k: S.add(Qtw(Z), S.scale(HB, lap(k)(Z)))
    qmeH = lambda Z, k: S.add(Qtw(Z), S.scale(HB * k[0], DH(Z)))
    ok = {"flow in the split gauge preserves the QME": True, "pushed-forward weight obeys the QME on E_hol": True,
          "(ii) pushforward intertwines the flows": True, "(iii) only kH matters": True}
    for trial in range(6):
        F = S.add(rnd(4, 6), rnd(3, 5), rnd(2, 4))
        Z = qme(F, PHI)                                                 # closed at Phi
        Zs, Z2 = flow(Z, PHI, PSI), flow(Z, PHI, PHI2)
        ok["flow in the split gauge preserves the QME"] &= not qme(Z, PHI) and not qme(Zs, PSI) and not qme(Z2, PHI2)
        Zh, Zhs, Zh2 = push(Z, PHI), push(Zs, PSI), push(Z2, PHI2)
        ok["pushed-forward weight obeys the QME on E_hol"] &= not qmeH(Zh, PHI) and not qmeH(Zhs, PSI)
        ok["(ii) pushforward intertwines the flows"] &= not S.sub(Zhs, flowH(Zh, PHI, PSI))
        ok["(iii) only kH matters"] &= not S.sub(Zh2, Zh)
    r.update(ok)
    log[name] = r
    print(f"== {name} ({time.time() - t0:.1f}s)")
    for k, v in r.items():
        print(f"   {k:60s} {v}")


if __name__ == "__main__":
    run("chiral")
    run("vector")
    json.dump(log, open(os.path.join(HERE13, "check_parametrix.json"), "w"), indent=1)
