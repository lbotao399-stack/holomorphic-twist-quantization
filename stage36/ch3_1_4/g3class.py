#!/usr/bin/env python3
"""Stage 36 / Ch3-4: the order-g^3 non-covariant (reference-pairing delta_{IJ}) content of s_1(phibar_A fhat_B) at the
level of the CLASS, i.e. after summing the lambdabar- and ghost-output representatives.

s_0 V_+ = d c - 2 lambdabar (engine), so a class is read in ghost language by lambdabar_a -> (1/2)(nabla_a c):
    lambdabar_a^D(p) -> (i/2) p_a c^D + (g/2) F_{D E X} V_a^E c^X.
s_0-exact pieces s_0(N phibar V_+ V_+) cancel in this reading (their lambdabar and d c parts combine to zero).
The order-g^3 class (outputs phibar, c, V with one derivative) is
    class_3 = C3 (ghost channel, all xi orders)  +  L3 (lambdabar channel) with lambdabar -> (i/2) p c
            + L2 (order g^2 lambdabar channel) with lambdabar -> (g/2) F V c.
Each graph's colour network is classified as covariant or non-covariant (index positions, majcompare.noncovariant);
the non-covariant part of class_3 is evaluated numerically (open indices) for su(3) 3, 3+3bar+1, the adjoint in a
random unitary basis (rho^T != -rho) and the adjoint in its real basis.  Usage: python3 g3class.py VARIANT"""
import json, pickle, sys
from collections import defaultdict
from pathlib import Path
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
import g3analyze as GA
import majcompare as MC
import analyze as AN

variant = sys.argv[1] if len(sys.argv) > 1 else "A"
c1, c2 = AN.cp
b1, b2 = AN.bp
E1, E2 = sp.symbols("e1 e2")
LB = GA.LB
VV = GA.VV
CC = sp.Symbol("cfield")


def load(name):
    p = HERE / "out" / name
    return pickle.load(open(p, "rb"))["store"] if p.exists() else None


def merged(*names):
    out = {}
    for n in names:
        s = load(n)
        if s is None:
            raise FileNotFoundError(n)
        for lab, d in s.items():
            out[f"{n}:{lab}"] = d
    return out


def reps():
    R = MC.reps()
    R0 = R["su3_adj"]
    rng = np.random.default_rng(11)
    U, _ = np.linalg.qr(rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)))
    R["su3_adj_complex_basis"] = dict(F=R0["F"], rho=np.einsum("ij,ajk,lk->ail", U, R0["rho"], U.conj()),
                                      Yb=np.einsum("ia,jb,kc,abc->ijk", U, U, U, R0["Yb"]),
                                      Y=np.einsum("ia,jb,kc,abc->ijk", U.conj(), U.conj(), U.conj(), R0["Y"]), U=U)
    return R


def classify(store, lk):
    cov, nc = defaultdict(dict), defaultdict(dict)
    for lab, d in store.items():
        for ck, e in d.items():
            for c0, net in GA.factors(ck):
                tgt = nc if MC.noncovariant(net, "phib:P", "f", lk) else cov
                tgt[lab][(net, c0)] = sp.expand(tgt[lab].get((net, c0), 0) + e)
    return cov, nc


def numeric(part, R, gens, free=("A", "B", "C", "D", "E")):
    acc = defaultdict(lambda: 0)
    for lab, d in part.items():
        for (net, c0), e in d.items():
            terms = GA.poly_terms(e, gens)
            if not terms:
                continue
            T = GA.tensor(net, R, list(free)) * complex(c0)
            for m, cf in terms.items():
                acc[m] = acc[m] + complex(cf) * T
    return acc


def main():
    L3 = merged(f"g3_{variant}_O1_3.pkl", f"g3_{variant}_O1_3_L_mix.pkl")
    C3 = merged(f"g3_{variant}_O1_3_c.pkl", f"g3_{variant}_O1_3_c_mix.pkl")
    L2 = merged(f"g3_{variant}_O1_2.pkl", f"g3_{variant}_O1_2_L_mix.pkl")
    lkPB = (0, 0, 0, 0, 1, 0, 0, 0)
    # lambdabar -> (i/2) p c  (L3 at zero momentum: p = the lambdabar-leg momentum c_a)
    L3c = {lab: {ck: sp.expand(e.subs({LB[0]: sp.I / 2 * c1 * CC, LB[1]: sp.I / 2 * c2 * CC}, simultaneous=True))
                 for ck, e in d.items()} for lab, d in L3.items()}
    C3c = {lab: {ck: sp.expand(e * CC) for ck, e in d.items()} for lab, d in C3.items()}
    _, ncL3 = classify(L3c, lkPB)
    _, ncC3 = classify(C3c, lkPB)
    _, ncL2 = classify(L2, lkPB)
    gens3 = [b1, b2, c1, c2, E1, E2, VV[0], VV[1], CC]
    out = dict(labels=dict(L3=sorted(L3), C3=sorted(C3), L2=sorted(L2)),
               noncov_labels=dict(L3=sorted(ncL3), C3=sorted(ncC3), L2=sorted(ncL2)))
    for rn, R in reps().items():
        a = numeric(ncL3, R, gens3)
        b = numeric(ncC3, R, gens3)
        keys = set(a) | set(b)
        tot = max([float(np.abs(a.get(k, 0) + b.get(k, 0)).max()) for k in keys] + [0.0])
        sa = max([float(np.abs(v).max()) for v in a.values()] + [0.0])
        sb = max([float(np.abs(v).max()) for v in b.values()] + [0.0])
        l2 = numeric(ncL2, R, [b1, b2, c1, c2] + list(LB), ("A", "B", "C", "D"))
        out[rn] = dict(noncov_lambdabar_channel_max=sa, noncov_ghost_channel_max=sb, noncov_class_total_max=tot,
                       noncov_order_g2_lambdabar_max=max([float(np.abs(v).max()) for v in l2.values()] + [0.0]))
        print(rn, out[rn], flush=True)
    json.dump(out, open(HERE / "out" / f"g3class_{variant}.json", "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
