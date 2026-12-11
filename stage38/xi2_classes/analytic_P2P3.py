#!/usr/bin/env python3
"""Second, independent evaluation of P2 and P3: the hand-derived closed formulas (README, "Analytic route")

  P2 = hbar N_loop (1/4)(-i) sum_{R,P,M} C_abc [ C^A_{Ba} C_{cBE} D^dd_A (xibar_D g5 g^M g^P g^R g_P g_M lam^E)(xibar_Y g_R lam^b)
                                            + C^A_{Ba} C_{bBE} D^dd_A (xibar_D g5 g^M g^P g^R lam^c)(xibar_Y g_R g_P g_M lam^E)
                                            + C_{aBE} C^A_{Bb}  D^dd_A (lbar^E g_M g_P g^R lam^c)(xibar_Y g_R g^P g^M g5 xi_D) ]
  P3 = hbar N_loop (1/2)(1/4)(-i) sum_{M,P,N} C^A_{BC} C_{BDE1} C_{CDE2} D^dd_A
          [ (xibar_1 g_M g^P g^N lam^E1)(xibar_2 g5 g^M g_P g_N lam^E2) + (xibar_1 g_M g_P g_N lam^E2)(xibar_2 g5 g^M g^P g^N lam^E1) ]

(g = 1; every index d-dimensional).  Derivation: the S_0 vertices turn a Y leg into an effective spinor
(lam^X -> -i hbar qslash g^M g5 xi D^dd for the D^dd vertex, lam^Z -> -i hbar qslash g_N lam^E for the gauge vertex),
Y(lam + Psi1 + Psi2)|_{Psi1 Psi2} by Majorana symmetry of C_d g^R, int q^P q^Q/q^6 -> g^PQ/4 N_loop.
Here the d-dimensional chains are evaluated directly: BMHV split of each contracted index, explicit 4d matrices,
metric part of the hat words (one factor n = d-4 per closed hat cycle).  No code of the ring engine is used
except the 4x4 matrices and the exact number class."""
import itertools, pickle
from collections import defaultdict
from fractions import Fraction as Fr
import numpy as np
import engine38 as E

GAM, G5, CUP = E.GAM, E.G5, E.CUP
F, C2 = E.structure_constants("su2")


def hat_metric(words, pairs):
    """words: lists of node ids; pairs: label contractions between nodes; returns {#cycles: coeff}"""
    return E.hat_value(words, pairs, [])


def chain_product(chains):
    """chains: list of (left_tag, factors, right_tag); factors: ('G', label) | ('g5',).  Each label occurs twice.
    Returns {npow: array over axes [chain0 left, chain0 right, chain1 left, ...]} where the chain value is
    left_field_l (C Pi)_{l r} right_field_r (left field: xi or lambda, giving xibar or lambdabar)."""
    labels = sorted({f[1] for _, fs, _ in chains for f in fs if f[0] == "G"})
    out = {}
    for hatset in itertools.product([False, True], repeat=len(labels)):
        ishat = dict(zip(labels, hatset))
        barl = [l for l in labels if not ishat[l]]
        # S_hat words and contractions
        words, occ = [], defaultdict(list)
        nid = itertools.count()
        for ci, (_, fs, _) in enumerate(chains):
            w = []
            for f in fs:
                if f[0] == "G" and ishat[f[1]]:
                    x = next(nid)
                    w.append(x)
                    occ[f[1]].append(x)
            words.append(w)
        pairs = [tuple(v) for v in occ.values()]
        assert all(len(p) == 2 for p in pairs)
        H = hat_metric(words, pairs)
        if not H:
            continue
        # 4d part
        shape = (4, 4) * len(chains)
        arr = E.zeros(shape)
        for vals in itertools.product(range(4), repeat=len(barl)):
            env = dict(zip(barl, vals))
            mats = []
            for (_, fs, _) in chains:
                M = CUP
                for f in fs:
                    if f[0] == "g5":
                        M = E.mm(M, G5)
                    elif ishat[f[1]]:
                        M = E.mm(M, G5)               # gammahat^m = gamma5 (x) Gamma^m
                    else:
                        M = E.mm(M, GAM[env[f[1]]])
                mats.append(M)
            t = mats[0]
            for M in mats[1:]:
                t = np.multiply.outer(t, M)
            arr = arr + t
        for k, v in H.items():
            out[k] = out[k] + arr * E.GQ(v) if k in out else arr * E.GQ(v)
    return out


def canon_add(acc, npow, arr, col1, col2, sign):
    """arr axes [lam(first in Grassmann order), lam(second), x_Y, x_D] with colours col1, col2 -> canonical
    order lam^(1) lam^(2) (colours 1, 2)"""
    if (col1, col2) == (1, 2):
        a = arr
    elif (col1, col2) == (2, 1):
        a = -np.transpose(arr, (1, 0, 2, 3))
    else:
        return
    a = a * E.GQ(sign)
    acc[npow] = acc[npow] + a if npow in acc else a


def P2_analytic(groups=False):
    pref = Fr(1, 4)
    MI = E.GQ(0, -1)
    accs = {"T1": {}, "T2": {}, "T3": {}}
    A_ = 0
    # T1: (xibar_D g5 g^M g^P g^R g_P g_M lam^E)(xibar_Y g_R lam^b): axes [xD, E, xY, b]
    t1 = chain_product([("xD", [("g5",), ("G", "M"), ("G", "P"), ("G", "R"), ("G", "P"), ("G", "M")], "lamE"),
                        ("xY", [("G", "R")], "lamb")])
    # T2: (xibar_D g5 g^M g^P g^R lam^c)(xibar_Y g_R g_P g_M lam^E): axes [xD, c, xY, E]
    t2 = chain_product([("xD", [("g5",), ("G", "M"), ("G", "P"), ("G", "R")], "lamc"),
                        ("xY", [("G", "R"), ("G", "P"), ("G", "M")], "lamE")])
    # T3: (lbar^E g_M g_P g^R lam^c)(xibar_Y g_R g^P g^M g5 xi_D): axes [E, c, xY, xD]
    t3 = chain_product([("lamE", [("G", "M"), ("G", "P"), ("G", "R")], "lamc"),
                        ("xY", [("G", "R"), ("G", "P"), ("G", "M"), ("g5",)], "xD")])
    rng = range(3)
    for a, b, c, B, Ee in itertools.product(rng, repeat=5):
        # T1 colour C_abc C^A_{Ba} C_{cBE}; externals lam^E (first), lam^b (second)
        w = F[a, b, c] * F[A_, B, a] * F[c, B, Ee]
        if w:
            for k, arr in t1.items():          # [xD, E, xY, b] -> [E, b, xY, xD]
                canon_add(accs["T1"], k, np.transpose(arr, (1, 3, 2, 0)) * E.GQ(Fr(w) * pref) * MI, Ee, b, 1)
        # T2 colour C_abc C^A_{Ba} C_{bBE}; externals lam^c (first), lam^E (second)
        w = F[a, b, c] * F[A_, B, a] * F[b, B, Ee]
        if w:
            for k, arr in t2.items():          # [xD, c, xY, E] -> [c, E, xY, xD]
                canon_add(accs["T2"], k, np.transpose(arr, (1, 3, 2, 0)) * E.GQ(Fr(w) * pref) * MI, c, Ee, 1)
        # T3 colour C_abc C_{aBE} C^A_{Bb}; externals lam^E (first), lam^c (second)
        w = F[a, b, c] * F[a, B, Ee] * F[A_, B, b]
        if w:
            for k, arr in t3.items():          # [E, c, xY, xD]
                canon_add(accs["T3"], k, arr * E.GQ(Fr(w) * pref) * MI, Ee, c, 1)
    tot = {}
    for g in accs.values():
        for k, v in g.items():
            tot[k] = tot[k] + v if k in tot else v
    return (tot, accs) if groups else tot


def P3_analytic():
    pref = Fr(1, 8)
    MI = E.GQ(0, -1)
    acc = {}
    A_ = 0
    # (xibar_1 g_M g^P g^N lam^E1)(xibar_2 g5 g^M g_P g_N lam^E2): axes [x1, E1, x2, E2]
    t = chain_product([("x1", [("G", "M"), ("G", "P"), ("G", "N")], "lamE1"),
                       ("x2", [("g5",), ("G", "M"), ("G", "P"), ("G", "N")], "lamE2")])
    rng = range(3)
    for B, Cc, D, E1, E2 in itertools.product(rng, repeat=5):
        w = F[A_, B, Cc] * F[B, D, E1] * F[Cc, D, E2]
        if not w:
            continue
        for k, arr in t.items():
            a = np.transpose(arr, (1, 3, 0, 2)) * E.GQ(Fr(w) * pref) * MI     # [E1, E2, x1, x2]
            # first term: lam^E1 (Grassmann first), lam^E2.  The second term,
            # (xibar_1 g_M g_P g_N lam^E2)(xibar_2 g5 g^M g^P g^N lam^E1) with colour C^A_BC C_BDE2 C_CDE1, is the
            # first one after renaming the dummies (P,N up/down, E1 <-> E2): factor 2.
            canon_add(acc, k, a, E1, E2, 2)
    return acc


if __name__ == "__main__":
    from calib_m5_m6 import sym_xi
    eng = pickle.load(open("out_P.pkl", "rb"))
    tot2, groups = P2_analytic(groups=True)
    e2 = eng["P2"][()]
    print("P2 analytic n-powers:", sorted(tot2), " engine:", sorted(e2))
    for k in sorted(set(tot2) | set(e2)):
        a = tot2.get(k, E.zeros((4, 4, 4, 4)))
        b = e2.get(k, E.zeros((4, 4, 4, 4)))
        print(f"  n^{k}: analytic == engine (unsymmetrized, xi_Y and xi_D distinguished):", E.is_zero(a - b),
              "| nonzero entries", sum(1 for i in np.ndindex(a.shape) if a[i]),
              "| xi-symmetrized zero:", E.is_zero(sym_xi(a, [2, 3])))
    # per group comparison with the engine records
    grp_eng = defaultdict(dict)
    for names, pairs, assign, r in eng["P2_graphs"]:
        ylegs = {}
        for a_, b_ in pairs:
            for x, y in ((a_, b_), (b_, a_)):
                if x[0] == 0:
                    ylegs[y[0]] = x[1]
        X, Z = ylegs[1], ylegs[2]
        g = "T1" if (X in (0, 1) and Z in (0, 1)) else ("T2" if Z == 2 else "T3")
        for k, arr in r.get((), {}).items():
            grp_eng[g][k] = grp_eng[g][k] + arr if k in grp_eng[g] else arr
    for g in ("T1", "T2", "T3"):
        for k in sorted(set(groups[g]) | set(grp_eng[g])):
            a = groups[g].get(k, E.zeros((4, 4, 4, 4)))
            b = grp_eng[g].get(k, E.zeros((4, 4, 4, 4)))
            print(f"  P2 group {g} n^{k}: analytic == engine:", E.is_zero(a - b),
                  "| nonzero:", sum(1 for i in np.ndindex(a.shape) if a[i]),
                  "| xi-sym zero:", E.is_zero(sym_xi(a, [2, 3])))
    tot3 = P3_analytic()
    e3 = eng["P3"][()]
    for k in sorted(set(tot3) | set(e3)):
        a = tot3.get(k, E.zeros((4, 4, 4, 4)))
        b = e3.get(k, E.zeros((4, 4, 4, 4)))
        print(f"P3 n^{k}: analytic == engine:", E.is_zero(a - b), "| nonzero entries",
              sum(1 for i in np.ndindex(a.shape) if a[i]), "| xi-symmetrized zero:", E.is_zero(sym_xi(a, [2, 3])))
    pickle.dump({"P2": tot2, "P2_groups": groups, "P3": tot3}, open("out_analytic.pkl", "wb"))
