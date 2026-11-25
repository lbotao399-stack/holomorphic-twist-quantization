"""Stage 8, H2: the regularized homotopy formula on functionals.

For each leg G_a -> G_b of G_xi -> G_mid -> G_split, on the two-mode twisted complex:
  T1  {Q, d_W} = s q^2 d_dG  on all monomials of degree <= 2   (W = G_a dG, dG = G_b - G_a);
      d_W is an odd operator (the dt-component of the propagator), d_dG an even one;
      the sign s fixes the orientation of the marked edge R_t = s G_t dG T
  T2  formula (4) of 'Gauge paths' for random bare data that do not solve anything:
      nabla_t Z - (Q + hbar Delta_L) Y = e^{hbar d_P} Xi + hbar d_R e^{hbar d_P} Theta
All arithmetic is exact (Gaussian rationals); kappa_eps, kappa_L, eps, L are independent rationals.
"""
import sys, os, json, random, time
OUT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(OUT, "..", "stage3"))
import sympy as sp
from setup3 import *

random.seed(20261120)
MOM = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7))
Q2 = qsq(MOM)
HB, T0 = Fr(1, 3), Fr(2, 5)                       # hbar and the point t on the path
EPS, LSC, KE, KL = Fr(1, 7), Fr(3, 4), Fr(5, 6), Fr(2, 9)   # eps, L, kappa_eps, kappa_L
C = (KE - KL) / Q2                                 # C_{eps,L}
TT = (EPS * KE - LSC * KL) / Q2 + (KE - KL) / Q2 ** 2   # T_{eps,L} = int l kappa_l dl
log = {}


def run(name):
    t0 = time.time()
    d = split_data(name)
    n = d["n"]
    one = sp.eye(n)
    Gmid = ex(d["Pi"] * d["G0"] * d["Pi"] + (one - d["Pi"]) * d["G0"] * (one - d["Pi"]))
    legs = {"G_xi -> G_mid": (d["G0"], Gmid), "G_mid -> G_split": (Gmid, d["Gsplit"])}
    modes = [MOM, neg(MOM)]
    S, idx = mode_space(d, modes)
    Q = S.derivation(lift(d, "M_tw", modes, idx), 1)
    D0 = S.laplacian(1)
    odd = lambda D: (lambda p: S.scale(Fr(-1, 2), S.add(D(D0(p)), D0(D(p)))))
    even = lambda D: (lambda p: S.scale(Fr(-1, 2), S.sub(D(D0(p)), D0(D(p)))))
    monos = [{m: gq(1)} for m in S.monomials(2)]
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

    DL = lambda p, k: S.add(Q(p), S.scale(HB * k, D0(p)))
    r = {}
    for leg, (Ga, Gb) in legs.items():
        dG = ex(Gb - Ga)
        if all(e == 0 for e in dG):
            r[leg] = "trivial (dG = 0)"
            continue
        d["dG"], d["W"], d["Gt"] = dG, ex(Ga * dG), ex(Ga + sp.Rational(T0.numerator, T0.denominator) * dG)
        ddG = odd(S.derivation(lift(d, "dG", modes, idx), 1))
        dW = even(S.derivation(lift(d, "W", modes, idx), 0))
        dGt = odd(S.derivation(lift(d, "Gt", modes, idx), 1))
        com = lambda p: S.add(Q(dW(p)), dW(Q(p)))          # graded commutator of two odd operators
        sgn = None
        for s in (1, -1):
            if all(not S.sub(com(p), S.scale(s * Q2, ddG(p))) for p in monos):
                sgn = s
        ok = sgn is not None
        t2 = True
        anti = all(not S.add(dW(D0(p)), D0(dW(p))) for p in monos)       # d_W anticommutes with Delta_0
        for trial in range(4):
            if not ok:
                t2 = False
                break
            F = S.add(rnd(4, 5), rnd(3, 5), rnd(2, 4))                # bare weight, arbitrary
            Z = expo(dGt, HB * C, F)
            ddGZ = ddG(Z)
            nablaZ = S.sub(S.scale(HB * C, ddGZ), S.scale(HB * LSC * KL, ddGZ))
            Y = S.scale(sgn * HB * TT, dW(Z))
            lhs = S.sub(nablaZ, DL(Y, KL))
            Theta = DL(F, KE)
            Xi = S.scale(-HB * EPS * KE, ddG(F))
            rhs = S.add(expo(dGt, HB * C, Xi), S.scale(sgn * HB * TT, dW(expo(dGt, HB * C, Theta))))
            t2 = t2 and not S.sub(lhs, rhs)
            t2 = t2 and not S.sub(DL(Z, KL), expo(dGt, HB * C, Theta))
        r[leg] = {"T1 {Q, d_W} = s q^2 d_dG, s": sgn, "T1b {d_W, Delta_0} = 0": anti,
                  "T2 formula (4), random bare data": t2}
    log[name] = r
    print(f"== {name} ({time.time()-t0:.1f}s)")
    for k, v in r.items():
        print("  ", k, ":", v)


if __name__ == "__main__":
    run("chiral")
    run("vector")
    json.dump(log, open(os.path.join(OUT, "check_homotopy.json"), "w"), indent=1)
