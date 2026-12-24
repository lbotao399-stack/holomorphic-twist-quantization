#!/usr/bin/env python3
"""Stage 25: pure N=1 SYM in BMHV dimensional regularization (Euclidean, manuscript conventions, Feynman gauge).

Action (d dimensions, weight e^{S/hbar}, tr over gl(N) with tr(t_a t_b) = delta_ab, F_abc = tr(t_a [t_b, t_c])):
    S = tr[ -1/4 F_MN F_MN - 1/2 (d.V)^2 + 1/2 Lambda^T C_d gamma^M nabla_M Lambda + 1/2 D D + cbar d_M nabla_M c ]
      + sum_Phi R_d[Phi] Phi^ddagger,
    R_d[V_M] = nabla_M c + i Xi^T C_d gamma_M Lambda,   R_d[Lambda] = -i Sigma^MN Xi F_MN + Xi D - g[c, Lambda],
    nabla = d + g[V, .],  Xi = (xi_+, xi_-, 0, 0) = (-1, 0, 0, 0)  (the twisting supercharge Q_-).
The bar parts are the manuscript action (checked in conventions.py); the hat parts are the BMHV continuation.
Vertices at xi^0 (the xi-linear c-bar/Lambda mixing from s Psi is O(xi) and does not enter O(xi) Ward graphs):
    gaugino-gluon, three-gluon, ghost-gluon.
Insertions at O(xi):
    E_f   = s_d f(d) = kappa_sigma (C_d gammahat^m nablahat_m Lambda)_{lambda_-}   (hat part of the lambda_- EOM),
    Delta_0 = 1/2 (S_d, S_d)|_{Phi^dd = 0} = -1/2 g F_abc (C_d gamma^M)_ij Lambda^a_i (i Xi^T C_d gamma_M Lambda^b) Lambda^c_j.
"""
import numpy as np
import sympy as sp
import conventions as CV
from bmhv import Slot, Term, Vertex

g = 1.0


def npm(M):
    return np.array(M.tolist(), dtype=complex)


C4 = npm(CV.C4)
CI = np.linalg.inv(C4)
GAM = [npm(x) for x in CV.GAMMA]
G5 = npm(CV.G5)
SIG = [npm(x) for x in CV.SIG]
XI = np.array([complex(x) for x in CV.XI4])

# propagator pieces for the engine:  G(p) = (i/(s p^2)) (pslash_bar C^-1 (x) 1 + gamma5 C^-1 (x) phat.Gamma)
GCI = np.array([GAM[mu] @ CI for mu in range(4)])      # axes [mu, a, b]
G5CI = G5 @ CI


class Model:
    GCI = GCI
    G5CI = G5CI


# ------------------------------------------------------------------------------------------- xi^0 vertices
def gaugino_gluon():
    t_bar = np.zeros((4, 4, 4), dtype=complex)                    # [i, M, j]
    for mu in range(4):
        t_bar[:, mu, :] = 0.5 * g * (C4 @ GAM[mu])
    bar = Term([Slot("L", "x"), Slot("V", "y"), Slot("L", "z")], t_bar,
               bilinears=[(0, 2, [])], colour=[("x", "y", "z")], name="gg_bar")
    hat = Term([Slot("L", "x"), Slot("V", "y", hat=True, label="m"), Slot("L", "z")], 0.5 * g * (C4 @ G5),
               bilinears=[(0, 2, ["m"])], colour=[("x", "y", "z")], name="gg_hat")
    return Vertex("gg", [bar, hat], 1)


def three_gluon():
    """-g F_abc (d_M V^a_N) V^b_M V^c_N ;  d_M -> i p(slot0)_M"""
    terms = []
    dd = np.eye(4, dtype=complex)
    # all bar: T[a, b, c, sigma] = -i g delta_ac delta_b sigma
    T = np.einsum("ac,bs->abcs", dd, dd) * (-1j * g)
    terms.append(Term([Slot("V", "x"), Slot("V", "y"), Slot("V", "z")], T, mom_slots=[0],
                      colour=[("x", "y", "z")], name="3g_bbb"))
    # slots 0,2 hat (same index), slot 1 bar
    T = dd * (-1j * g)                                            # [b, sigma]
    terms.append(Term([Slot("V", "x", True, "n"), Slot("V", "y"), Slot("V", "z", True, "n")], T, mom_slots=[0],
                      colour=[("x", "y", "z")], name="3g_hbh"))
    # slot 1 hat: momentum of slot 0 along the same hat index
    T = dd * (-1j * g)                                            # [a, c]
    terms.append(Term([Slot("V", "x"), Slot("V", "y", True, "m"), Slot("V", "z")], T, hat_mom=[(0, "m")],
                      colour=[("x", "y", "z")], name="3g_bhb"))
    T = np.array(-1j * g)
    terms.append(Term([Slot("V", "x", True, "n"), Slot("V", "y", True, "m"), Slot("V", "z", True, "n")], T,
                      hat_mom=[(0, "m")], colour=[("x", "y", "z")], name="3g_hhh"))
    return Vertex("3g", terms, 1)


def ghost_gluon():
    """g F_abc cbar^a d_M (V^b_M c^c) = g F_abc (-i p_cbar)_M cbar^a V^b_M c^c"""
    dd = np.eye(4, dtype=complex)
    bar = Term([Slot("cb", "x"), Slot("V", "y"), Slot("c", "z")], dd * (-1j * g), mom_slots=[0],
               colour=[("x", "y", "z")], name="gh_bar")
    hat = Term([Slot("cb", "x"), Slot("V", "y", True, "m"), Slot("c", "z")], np.array(-1j * g),
               hat_mom=[(0, "m")], colour=[("x", "y", "z")], name="gh_hat")
    return Vertex("gh", [bar, hat], 1)


# ------------------------------------------------------------------------------------------- operator factors
def kappa_sigma():
    """Q_4 f_part = -kappa_sigma (C gamma^mu d_mu Lambda)_{lambda_-}  (fixes the lambda_-^dd coefficient of the letter)"""
    p = sp.symbols("p0:4")
    Lam = sp.symbols("L0:4")
    S = CV.SIG
    Cg = [CV.C4 * CV.GAMMA[mu] for mu in range(4)]
    QV = [sp.I * sum(CV.XI4[i] * Cg[mu][i, j] * Lam[j] for i in range(4) for j in range(4)) for mu in range(4)]
    pp = [sum(S[mu][0, da] * sp.I * p[mu] for mu in range(4)) for da in range(2)]      # d_{+da} -> i p_{+da}
    Vp = [sum(S[mu][0, da] * QV[mu] for mu in range(4)) for da in range(2)]
    Qf = sp.expand(sp.I / 2 * (pp[0] * Vp[1] - pp[1] * Vp[0]))
    eom = sp.expand(sum(Cg[mu][CV.L_MINUS, j] * sp.I * p[mu] * Lam[j] for mu in range(4) for j in range(4)))
    ratio = sp.simplify(-Qf / eom)
    assert ratio.free_symbols == set(), ratio
    return complex(ratio)


KS = kappa_sigma()


def E_f(col="A"):
    """E_f^A = kappa_sigma [(C4 gamma5)_{1 j} Gamma^m (d^_m Lambda_j + g [V^_m, Lambda]_j)]"""
    row = (C4 @ G5)[CV.L_MINUS, :]
    lin = Term([Slot("L", "x")], KS * 1j * row, hat_mom=[(0, "m")], bilinears=[("c", 0, ["m"])],
               colour=[("d", "x", col)], name="Ef_lin")
    nl = Term([Slot("V", "y", True, "m"), Slot("L", "z")], KS * g * row, bilinears=[("c", 1, ["m"])],
              colour=[(col, "y", "z")], name="Ef_nl", order=1)
    return [lin, nl]


def f_part(col="B"):
    """(i/2)(d_{+1}V_{+2} - d_{+2}V_{+1} + g[V_{+1}, V_{+2}])^col   (bar components only)"""
    T = np.zeros((4, 4), dtype=complex)                 # [nu (V index), sigma (momentum)]
    for nu in range(4):
        for s in range(4):
            T[nu, s] = 0.5j * 1j * (SIG[s][0, 0] * SIG[nu][0, 1] - SIG[s][0, 1] * SIG[nu][0, 0])
    lin = Term([Slot("V", "x")], T, mom_slots=[0], colour=[("d", "x", col)], name="f_lin")
    T2 = np.zeros((4, 4), dtype=complex)
    for nu in range(4):
        for rho in range(4):
            T2[nu, rho] = 0.5j * g * SIG[nu][0, 0] * SIG[rho][0, 1]
    nl = Term([Slot("V", "y"), Slot("V", "z")], T2, colour=[(col, "y", "z")], name="f_nl", order=1)
    return [lin, nl]


def spinor_component(j, col):
    """the component Lambda_j (j = 0: lambda_+, 1: lambda_-, 2: lambdabar_+dot, 3: lambdabar_-dot), as zeta^T C_d Lambda"""
    T = np.zeros(4, dtype=complex)
    T[j] = 1
    return [Term([Slot("L", "x")], T, bilinears=[("c", 0, [])], colour=[("d", "x", col)], name=f"L{j}")]


def ghost_c(col):
    return [Term([Slot("c", "x")], np.array(1.0 + 0j), colour=[("d", "x", col)], name="c")]


def product(f1, f2, name):
    """operator product f1 * f2 (slot order f1 then f2)"""
    out = []
    for a in f1:
        for b in f2:
            n1 = len(a.slots)
            slots = []
            for s in a.slots:
                slots.append(Slot(s.f, "1" + s.col, s.hat, None if s.label is None else "1" + s.label))
            for s in b.slots:
                slots.append(Slot(s.f, "2" + s.col, s.hat, None if s.label is None else "2" + s.label))
            # tensor axes: [a bar slots, b bar slots, a mom, b mom]  -> reorder to [all bar slots..., all mom...]
            na_b = sum(1 for s in a.slots if s.axis())
            nb_b = sum(1 for s in b.slots if s.axis())
            na_m, nb_m = len(a.mom_slots), len(b.mom_slots)
            T = np.multiply.outer(a.tensor, b.tensor)
            perm = list(range(na_b)) + list(range(na_b + na_m, na_b + na_m + nb_b)) + \
                list(range(na_b, na_b + na_m)) + list(range(na_b + na_m + nb_b, na_b + na_m + nb_b + nb_m))
            T = np.transpose(T, perm)
            mom = list(a.mom_slots) + [n1 + j for j in b.mom_slots]
            hm = [(si, "1" + l) for si, l in a.hat_mom] + [(n1 + si, "2" + l) for si, l in b.hat_mom]
            bil = [(x if x == "c" else x, y if y == "c" else y, ["1" + w for w in ws]) for x, y, ws in a.bilinears] + \
                  [(x if x == "c" else n1 + x, y if y == "c" else n1 + y, ["2" + w for w in ws]) for x, y, ws in b.bilinears]
            def rc(c, pre, cols):
                return tuple(pre + x if x in cols else x for x in c) if c[0] != "d" else \
                    ("d",) + tuple(pre + x if x in cols else x for x in c[1:])
            ca = {s.col for s in a.slots}
            cb = {s.col for s in b.slots}
            col = [rc(c, "1", ca) for c in a.colour] + [rc(c, "2", cb) for c in b.colour]
            out.append(Term(slots, T, mom, hm, bil, col, name=f"{a.name}*{b.name}", order=a.order + b.order))
    return Vertex(name, out, 0)


def delta0():
    """-1/2 g F_abc (C_d gamma^M)_ij Lambda^a_i (i Xi^T C_d gamma_M Lambda^b) Lambda^c_j, slots (L^a, L^b, L^c)"""
    tb = np.zeros((4, 4, 4), dtype=complex)            # [i, b, j]
    for mu in range(4):
        tb += np.einsum("ij,b->ibj", C4 @ GAM[mu], XI @ (C4 @ GAM[mu]))
    tb *= -0.5 * g * 1j
    bar = Term([Slot("L", "x"), Slot("L", "y"), Slot("L", "z")], tb,
               bilinears=[(0, 2, []), ("c", 1, [])], colour=[("x", "y", "z")], name="D0_bar")
    th = np.einsum("ij,b->ibj", C4 @ G5, XI @ (C4 @ G5)) * (-0.5 * g * 1j)
    hat = Term([Slot("L", "x"), Slot("L", "y"), Slot("L", "z")], th,
               bilinears=[(0, 2, ["m"]), ("c", 1, ["m"])], colour=[("x", "y", "z")], name="D0_hat")
    return Vertex("Delta0", [bar, hat], 1)


def QV_bar_spinor():
    """s V_mu = i Xi^T C gamma_mu Lambda : the vector i (Xi^T C gamma_mu)_j"""
    return np.array([1j * (XI @ (C4 @ GAM[mu])) for mu in range(4)])


if __name__ == "__main__":
    print("kappa_sigma =", KS)
    print("Delta0 bar tensor nonzero entries:", int(np.count_nonzero(np.abs(delta0().terms[0].tensor) > 1e-12)))


def ghost_dc(a, col):
    """d_{+a} c = sig^mu_{+a} d_mu c  (d -> i p)"""
    T = np.array([1j * SIG[mu][0, a] for mu in range(4)])
    return [Term([Slot("c", "x")], T, mom_slots=[0], colour=[("d", "x", col)], name=f"dc{a}")]


def scaled(vertex, c):
    """multiply every term of an operator by c"""
    out = []
    for t in vertex.terms:
        out.append(Term(t.slots, t.tensor * c, t.mom_slots, t.hat_mom, t.bilinears, t.colour, t.name, t.order))
    return Vertex(vertex.name, out, vertex.order)


def mixing():
    """O(xi) quadratic term of the gauge-fixed action: tr cbar d_M (s V_M)|_xi = tr cbar d_M (i Xi^T C_d gamma_M Lambda)
    = sum_M p(cbar)_M (Xi^T C_d gamma^M)_j cbar Lambda_j   (d_M on Lambda -> i p_Lambda = -i p_cbar)."""
    tb = np.array([[XI @ (C4 @ GAM[s])][0] for s in range(4)]).T          # [j, sigma]
    bar = Term([Slot("cb", "x"), Slot("L", "y")], tb, mom_slots=[0], bilinears=[("c", 1, [])],
               colour=[("d", "x", "y")], name="mix_bar")
    hat = Term([Slot("cb", "x"), Slot("L", "y")], XI @ (C4 @ G5), hat_mom=[(0, "m")], bilinears=[("c", 1, ["m"])],
               colour=[("d", "x", "y")], name="mix_hat")
    return Vertex("mix", [bar, hat], 0)

