#!/usr/bin/env python3
"""Vertices of Paper I (s02_axioms.tex eq:S0, s04_origins.tex s04:eq:dsusy) for engine38, g = 1 (powers of g
restored by hand).  Spinor axes: a lower-index field psi_A (lambda, xi) contracts an upper index of the tensor,
the antifield lambda^{dd A} a lower one.  BMHV split of every gamma^M:
    bar  M = mu:  gamma^mu (x) 1          hat  M = m:  gamma5 (x) Gamma^m      (letters of the S_hat words)
    C_d gamma^M  -> (C gamma^mu) (x) C_hat   |   (C gamma5) (x) (C_hat Gamma^m)
    gamma5 gamma^M -> gamma5 gamma^mu (x) 1  |   1 (x) Gamma^m
Insertions (sign +1): Y_SUSY = Delta_SUSY, Y_Ld = lambda^dd part of Delta_0|xi^2 (its g C V lambda piece),
Y_Dd = D^dd part of Delta_0|xi^2.  S_0 vertices (sign -1, i.e. -1/hbar): gauge, mixing S_{lambda c'}, BRST
antifield vertices, D^dd vertex, ghost-gluon, ...
"""
import numpy as np

from engine38 import GAM, G5, CUP, ONE4, Slot, Term, Vertex, mm, GQ, zeros

HALF = GQ(1, 0) / 2
MI = GQ(0, -1)
CG = [mm(CUP, GAM[mu]) for mu in range(4)]
CG5 = mm(CUP, G5)
CG5G = [mm(CUP, G5, GAM[mu]) for mu in range(4)]


def T(shape, fill):
    a = zeros(shape)
    for idx in np.ndindex(shape):
        a[idx] = fill(*idx)
    return a


# ------------------------------------------------------------------------------------------------ insertions
def Y_susy():
    """-(i g/2) C_ABC (lbar^A gamma^M lam^C)(xibar gamma_M lam^B); slots lam^A, lam^C, lam^B, xi"""
    sl = lambda hat: [Slot("L", "A"), Slot("L", "C"), Slot("L", "B"), Slot("xi")]
    bar = T((4, 4, 4, 4), lambda a, c, b, x: sum((CG[mu][a, c] * CG[mu][x, b] for mu in range(4)), GQ(0)) * MI * HALF)
    hat = T((4, 4, 4, 4), lambda a, c, b, x: CG5[a, c] * CG5[x, b] * MI * HALF)
    col = [("C", 0, 2, 1)]
    return Vertex("Y_susy", [
        Term(sl(0), bar, bilinears=[(0, 1, []), (3, 2, [])], colour=col, name="Ys_bar"),
        Term(sl(1), hat, bilinears=[(0, 1, ["m"]), (3, 2, ["m"])], colour=col, name="Ys_hat")], +1)


def Y_Dd():
    """-i g C^A_BC (xibar gamma_M lam^B)(xibar gamma5 gamma^M lam^C) D^dd_A; slots lam^B, lam^C, Dd_A, xi, xi"""
    sl = [Slot("L", "B"), Slot("L", "C"), Slot("Dd", "A"), Slot("xi"), Slot("xi")]
    bar = T((4, 4, 4, 4), lambda b, c, x1, x2: sum((CG[mu][x1, b] * CG5G[mu][x2, c] for mu in range(4)), GQ(0)) * MI)
    hat = T((4, 4, 4, 4), lambda b, c, x1, x2: CG5[x1, b] * CUP[x2, c] * MI)
    col = [("C", 2, 0, 1)]
    return Vertex("Y_Dd", [
        Term(sl, bar, bilinears=[(3, 0, []), (4, 1, [])], colour=col, name="YD_bar"),
        Term(sl, hat, bilinears=[(3, 0, ["m"]), (4, 1, ["m"])], colour=col, name="YD_hat")], +1)


def Y_Ld():
    """[(g^M g^N xi)(xibar g_N nabla_M lam) - xi(xibar g^M nabla_M lam) + (g5 xi)(xibar g5 g^M nabla_M lam)
        + (xibar g^M xi) nabla_M lam]_A lam^{dd A}, piece nabla_M lam^A -> g C^A_DE V_M^D lam^E.
    slots lam^E, V^D_M, Ld_A, xi1, xi2"""
    col = [("C", 2, 1, 0)]
    out = []
    sb = lambda: [Slot("L", "E"), Slot("V", "D"), Slot("Ld", "A"), Slot("xi"), Slot("xi")]
    sh = lambda: [Slot("L", "E"), Slot("V", "D", hat=True, label="m"), Slot("Ld", "A"), Slot("xi"), Slot("xi")]
    # term 1
    out.append(Term(sb(), T((4, 4, 4, 4, 4), lambda e, mu, ld, x1, x2: sum((mm(GAM[mu], GAM[nu])[ld, x1] * CG[nu][x2, e] for nu in range(4)), GQ(0))),
                    bilinears=[(2, 3, []), (4, 0, [])], colour=col, name="L1_bb"))
    out.append(Term(sb(), T((4, 4, 4, 4, 4), lambda e, mu, ld, x1, x2: mm(GAM[mu], G5)[ld, x1] * CG5[x2, e]),
                    bilinears=[(2, 3, ["n"]), (4, 0, ["n"])], colour=col, name="L1_bh"))
    out.append(Term(sh(), T((4, 4, 4, 4), lambda e, ld, x1, x2: sum((mm(G5, GAM[nu])[ld, x1] * CG[nu][x2, e] for nu in range(4)), GQ(0))),
                    bilinears=[(2, 3, ["m"]), (4, 0, [])], colour=col, name="L1_hb"))
    out.append(Term(sh(), T((4, 4, 4, 4), lambda e, ld, x1, x2: ONE4[ld, x1] * CG5[x2, e]),
                    bilinears=[(2, 3, ["m", "n"]), (4, 0, ["n"])], colour=col, name="L1_hh"))
    # term 2
    out.append(Term(sb(), T((4, 4, 4, 4, 4), lambda e, mu, ld, x1, x2: -(ONE4[ld, x1] * CG[mu][x2, e])),
                    bilinears=[(2, 3, []), (4, 0, [])], colour=col, name="L2_b"))
    out.append(Term(sh(), T((4, 4, 4, 4), lambda e, ld, x1, x2: -(ONE4[ld, x1] * CG5[x2, e])),
                    bilinears=[(2, 3, []), (4, 0, ["m"])], colour=col, name="L2_h"))
    # term 3
    out.append(Term(sb(), T((4, 4, 4, 4, 4), lambda e, mu, ld, x1, x2: G5[ld, x1] * CG5G[mu][x2, e]),
                    bilinears=[(2, 3, []), (4, 0, [])], colour=col, name="L3_b"))
    out.append(Term(sh(), T((4, 4, 4, 4), lambda e, ld, x1, x2: G5[ld, x1] * CUP[x2, e]),
                    bilinears=[(2, 3, []), (4, 0, ["m"])], colour=col, name="L3_h"))
    # term 4
    out.append(Term(sb(), T((4, 4, 4, 4, 4), lambda e, mu, ld, x1, x2: CG[mu][x1, x2] * ONE4[ld, e]),
                    bilinears=[(3, 4, []), (2, 0, [])], colour=col, name="L4_b"))
    out.append(Term(sh(), T((4, 4, 4, 4), lambda e, ld, x1, x2: CG5[x1, x2] * ONE4[ld, e]),
                    bilinears=[(3, 4, ["m"]), (2, 0, [])], colour=col, name="L4_h"))
    return Vertex("Y_Ld", out, +1)


# ------------------------------------------------------------------------------------------------ S_0 vertices
def gauge():
    """1/2 g C_BDE lbar^B gamma^M lam^E V^D_M; slots lam^B, lam^E, V^D"""
    col = [("C", 0, 2, 1)]
    bar = T((4, 4, 4), lambda b, e, mu: CG[mu][b, e] * HALF)
    hat = T((4, 4), lambda b, e: CG5[b, e] * HALF)
    return Vertex("gauge", [
        Term([Slot("L", "B"), Slot("L", "E"), Slot("V", "D")], bar, bilinears=[(0, 1, [])], colour=col, name="g_bar"),
        Term([Slot("L", "B"), Slot("L", "E"), Slot("V", "D", True, "m")], hat, bilinears=[(0, 1, ["m"])], colour=col, name="g_hat")], -1)


def mixing():
    """S_{lam c'} = -i (xibar gamma_M lam^A) d^M c'_A = (xibar qslash lam^A) c'_A, q = momentum of c'; slots lam, c', xi"""
    col = [("d", 0, 1)]
    bar = T((4, 4, 4), lambda a, x, mu: CG[mu][x, a])
    hat = T((4, 4), lambda a, x: CG5[x, a])
    sl = [Slot("L", "A"), Slot("cb", "A"), Slot("xi")]
    return Vertex("mix", [
        Term(sl, bar, mom_slots=[1], bilinears=[(2, 0, [])], colour=col, name="mix_bar"),
        Term(sl, hat, hat_mom=[(1, "m")], bilinears=[(2, 0, ["m"])], colour=col, name="mix_hat")], -1)


def brst_lambda():
    """g C^A_BC c^B lam^C_A lam^{dd A}_A; slots c^B, lam^C, Ld_A"""
    return Vertex("brst_L", [Term([Slot("c", "B"), Slot("L", "C"), Slot("Ld", "A")], ONE4.copy(),
                                  bilinears=[(1, 2, [])], colour=[("C", 2, 0, 1)], name="brstL")], -1)


def Dd_vertex():
    """g C^A_BC (xibar gamma5 gamma^M lam^C) V^B_M D^dd_A; slots lam^C, V^B, Dd_A, xi"""
    col = [("C", 2, 1, 0)]
    bar = T((4, 4, 4), lambda c, mu, x: CG5G[mu][x, c])
    hat = T((4, 4), lambda c, x: CUP[x, c])
    return Vertex("Dd", [
        Term([Slot("L", "C"), Slot("V", "B"), Slot("Dd", "A"), Slot("xi")], bar, bilinears=[(3, 0, [])], colour=col, name="Dd_bar"),
        Term([Slot("L", "C"), Slot("V", "B", True, "m"), Slot("Dd", "A"), Slot("xi")], hat, bilinears=[(3, 0, ["m"])], colour=col, name="Dd_hat")], -1)


def ghost_gluon():
    """-g C^A_BC V^B_M c^C d^M c'_A  (d^M c' -> i q_{c'}); slots V^B, c^C, c'_A"""
    col = [("C", 2, 0, 1)]
    bar = T((4, 4), lambda mu, nu: (GQ(0, -1) if mu == nu else GQ(0)))
    return Vertex("ghg", [
        Term([Slot("V", "B"), Slot("c", "C"), Slot("cb", "A")], bar, mom_slots=[2], colour=col, name="ghg_bar"),
        Term([Slot("V", "B", True, "m"), Slot("c", "C"), Slot("cb", "A")], GQ(0, -1), hat_mom=[(2, "m")], colour=col, name="ghg_hat")], -1)


def brst_V():
    """-g C^A_BC V^B_M c^C V^{M dd}_A; slots V^B, c^C, Vd_A (external V^dd bar)"""
    col = [("C", 2, 0, 1)]
    bar = T((4, 4), lambda mu, nu: (GQ(-1) if mu == nu else GQ(0)))
    return Vertex("brst_V", [Term([Slot("V", "B"), Slot("c", "C"), Slot("Vd", "A")], bar, colour=col, name="brstV")], -1)


def VVV():
    """cubic part of 1/4 F^A_MN F_A^MN (F = dV - dV + g C VV):  g C_ABC (d_M V_N^A) V^{M B} V^{N C};
    d_M V^A -> i k_M (k = momentum of the V^A slot); slots V^A, V^B, V^C; four BMHV branches of (M, N)"""
    col = [("C", 0, 1, 2)]
    I = GQ(0, 1)
    d = lambda a, b: (I if a == b else GQ(0))
    return Vertex("VVV", [
        # M bar, N bar: axes [A nu, B mu, C rho, k mu']
        Term([Slot("V", "A"), Slot("V", "B"), Slot("V", "C")],
             T((4, 4, 4, 4), lambda nu, mu, rho, kk: d(nu, rho) if mu == kk else GQ(0)), mom_slots=[0], colour=col, name="VVV_bb"),
        # M hat, N bar: axes [A nu, C rho]; hat k of slot A along label m = V^B's hat index
        Term([Slot("V", "A"), Slot("V", "B", True, "m"), Slot("V", "C")],
             T((4, 4), lambda nu, rho: d(nu, rho)), hat_mom=[(0, "m")], colour=col, name="VVV_hb"),
        # M bar, N hat: axes [B mu, k mu']; V^A and V^C share the hat label n
        Term([Slot("V", "A", True, "n"), Slot("V", "B"), Slot("V", "C", True, "n")],
             T((4, 4), lambda mu, kk: d(mu, kk)), mom_slots=[0], colour=col, name="VVV_bh"),
        # M hat, N hat
        Term([Slot("V", "A", True, "n"), Slot("V", "B", True, "m"), Slot("V", "C", True, "n")],
             I, hat_mom=[(0, "m")], colour=col, name="VVV_hh")], -1)
