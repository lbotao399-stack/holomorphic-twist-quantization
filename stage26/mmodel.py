#!/usr/bin/env python3
"""Stage 26: N=1 SYM with one adjoint chiral multiplet (W = y tr phi^3 / 3) in BMHV DR, four-component Majorana form.

Manuscript action (stage23/manuscript_cubic.py, covariant connection, source Yukawa ordering), Euclidean, weight e^S:
  L_mat = tr[ -nabla phibar.nabla phi + i sigbar^mu psibar nabla_mu psi + Fbar F
              - sqrt2 g eps^{ab} phibar[lambda_a, psi_b] - sqrt2 g eps^{ab} psibar_a[lambdabar_b, phi] - i g phibar[D, phi] ]
  L_W   = tr[ y F phi phi + y eps^{ab} phi psi_a psi_b + ybar Fbar phibar phibar - ybar eps^{ab} phibar psibar_a psibar_b ]
  Q_- (xi = (0,1)):  s phi = -i sqrt2 xi^a psi_a,  s psi_a = -i sqrt2 xi_a F,  s psibar_da = sqrt2 xi^b sig^mu_{b da} nabla_mu phibar,
                     s Fbar = -sqrt2 xi^b sig^mu_{b da} eps^{da dc} nabla_mu psibar_dc - 2 i g xi^a [lambda_a, phibar],
                     s phibar = s F = 0  (BRST parts -g[c, .] are exact in d dimensions and omitted here).
Majorana form: Psi = (psi_+, psi_-, psibar_+dot, psibar_-dot); i sigbar psibar d psi = 1/2 Psi^T C gamma^mu d Psi (as Lambda).
The adjoint is real, so 1/2 Psi^T C_d gamma^M nabla_M Psi is BRST invariant in d dimensions.
d-dimensional continuation of the O(xi) transformations: every gamma^M and nabla_M is continued fully,
    s Psi = Xi_F F + gamma^M Xi_phi nabla_M phibar,   s Fbar = Xi_Fb^T C_d gamma^M nabla_M Psi - 2 i g ...,
    s D = Xi_D^T C_d gamma^M nabla_M Lambda,  s Lambda = -i Sigma^{MN} Xi F_MN + Xi D,  s V_M = i Xi^T C_d gamma_M Lambda,
so that the free d-dimensional action is invariant; the letters phibar and psi_+ = zeta^T C_d Psi are closed exactly
(rank-one hat bilinears between commuting constants vanish).  The breaking is Delta = s_d S_d, built here term by term.
"""
import itertools, sys
from collections import defaultdict
from pathlib import Path
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "stage25"))
import bmhv as B
import conventions as CV
import model as MD
import fp as FP

FP.SIG = MD.SIG
g = 1.0
SQ2 = np.sqrt(2.0)
C4, GAM, G5, XI4 = MD.C4, MD.GAM, MD.G5, MD.XI
SIG = MD.SIG
XI_UP = np.array([0, 1], dtype=complex)            # xi^a
XI_LO = np.array([-1, 0], dtype=complex)           # xi_a
EPS = np.array([[0, 1], [-1, 0]], dtype=complex)   # eps^{ab} (= eps^{da dc})

# ------------------------------------------------------------------------------------------------ field types
B.PARITY.update({"S": 0, "Sb": 0, "F": 0, "Fb": 0, "D": 0})
B.HAS_AXIS.update({"S": False, "Sb": False, "F": False, "Fb": False, "D": False})
CONST_LINE = {"F", "Fb", "D"}


class SSlot(B.Slot):
    """slot with a species tag for spinors: 'G' gaugino, 'P' matter fermion"""
    __slots__ = ("sp",)

    def __init__(self, f, col, hat=False, label=None, sp="G"):
        B.Slot.__init__(self, f, col, hat, label)
        self.sp = sp


def species(s):
    return getattr(s, "sp", "G")


def can_line(a, b):
    if a.f == "V" and b.f == "V":
        return a.hat == b.hat
    if a.f == "L" and b.f == "L":
        return species(a) == species(b)
    return {a.f, b.f} in ({"c", "cb"}, {"S", "Sb"}, {"F", "Fb"}) or (a.f == "D" and b.f == "D")


B.can_line = can_line


# ------------------------------------------------------------------------------------------------ 4-component data
def solve_left(target_rows):
    """find Xi (left-handed, components 2,3 zero) with (Xi^T C gamma^mu)_j = target[mu][j]"""
    x = np.zeros(2, dtype=complex)
    A, b = [], []
    for mu in range(4):
        M = (C4 @ GAM[mu])
        for j in range(4):
            A.append([M[0, j], M[1, j]])
            b.append(target_rows[mu][j])
    sol, res, *_ = np.linalg.lstsq(np.array(A), np.array(b), rcond=None)
    assert np.abs(np.array(A) @ sol - np.array(b)).max() < 1e-12
    return np.array([sol[0], sol[1], 0, 0])


def solve_gamma_xi(target_cols):
    """find Xi (left-handed) with (gamma^mu Xi)_i = target[mu][i]"""
    A, b = [], []
    for mu in range(4):
        for i in range(4):
            A.append([GAM[mu][i, 0], GAM[mu][i, 1]])
            b.append(target_cols[mu][i])
    sol, *_ = np.linalg.lstsq(np.array(A), np.array(b), rcond=None)
    assert np.abs(np.array(A) @ sol - np.array(b)).max() < 1e-12
    return np.array([sol[0], sol[1], 0, 0])


# s psibar_da = sqrt2 xi^b sig^mu_{b da} d_mu phibar  =  (gamma^mu Xi_phi)_{2+da} d_mu phibar
XI_PHI = solve_gamma_xi([[0, 0] + [SQ2 * sum(XI_UP[b] * SIG[mu][b, da] for b in range(2)) for da in range(2)]
                         for mu in range(4)])
# s Fbar = -sqrt2 xi^b sig^mu_{b da} eps^{da dc} d_mu psibar_dc = (Xi_Fb^T C gamma^mu)_j d_mu Psi_j
XI_FB = solve_left([[0, 0] + [-SQ2 * sum(XI_UP[b] * SIG[mu][b, da] * EPS[da, dc] for b in range(2) for da in range(2))
                              for dc in range(2)] for mu in range(4)])
# s D = -i xi^a sig^mu_{a da} eps^{da dc} d_mu lambdabar_dc = (Xi_D^T C gamma^mu)_j d_mu Lambda_j
XI_D = solve_left([[0, 0] + [-1j * sum(XI_UP[a] * SIG[mu][a, da] * EPS[da, dc] for a in range(2) for da in range(2))
                             for dc in range(2)] for mu in range(4)])
V_F = np.array([-1j * SQ2 * XI_LO[0], -1j * SQ2 * XI_LO[1], 0, 0])      # s psi_a = -i sqrt2 xi_a F
R_PHI = np.array([-1j * SQ2 * XI_UP[0], -1j * SQ2 * XI_UP[1], 0, 0])    # s phi = -i sqrt2 xi^a psi_a
SIGMN = [[(GAM[m] @ GAM[n] - GAM[n] @ GAM[m]) / 4 for n in range(4)] for m in range(4)]


# ------------------------------------------------------------------------------------------------ action terms
T_ = B.Term


def term(slots, tensor, mom=(), hm=(), bil=(), col=(), name="", order=0):
    return T_(slots, tensor, mom, hm, bil, col, name, order)


def kinetic_spinor(sp_):
    """1/2 Psi^T C_d gamma^M d_M Psi  (d on the second slot)"""
    S = lambda c: SSlot("L", c, sp=sp_)
    bar = term([S("x"), S("y")], np.einsum("mij->ijm", np.array([0.5j * (C4 @ GAM[mu]) for mu in range(4)])), mom=[1],
               bil=[(0, 1, [])], col=[("d", "x", "y")], name=f"kin_{sp_}_bar")
    hat = term([S("x"), S("y")], 0.5j * (C4 @ G5), hm=[(1, "m")], bil=[(0, 1, ["m"])], col=[("d", "x", "y")],
               name=f"kin_{sp_}_hat")
    return [bar, hat]


def FbF():
    return [term([SSlot("Fb", "x"), SSlot("F", "y")], np.array(1.0 + 0j), col=[("d", "x", "y")], name="FbF")]


def DD():
    return [term([SSlot("D", "x"), SSlot("D", "y")], np.array(0.5 + 0j), col=[("d", "x", "y")], name="DD")]


def fermion_gluon(sp_):
    """1/2 g Psi^T C_d gamma^M [V_M, Psi]"""
    S = lambda c: SSlot("L", c, sp=sp_)
    t_bar = np.zeros((4, 4, 4), dtype=complex)
    for mu in range(4):
        t_bar[:, mu, :] = 0.5 * g * (C4 @ GAM[mu])
    bar = term([S("x"), SSlot("V", "y"), S("z")], t_bar, bil=[(0, 2, [])], col=[("x", "y", "z")], name=f"{sp_}g_bar")
    hat = term([S("x"), SSlot("V", "y", True, "m"), S("z")], 0.5 * g * (C4 @ G5), bil=[(0, 2, ["m"])],
               col=[("x", "y", "z")], name=f"{sp_}g_hat")
    return [bar, hat]


def scalar_gluon():
    """-g tr(d phibar [V, phi]) - g tr([V, phibar] d phi) = -i g F_{xyz} (p_x - p_z)_M V^y_M phibar^x phi^z"""
    dd = np.eye(4, dtype=complex)
    s = [SSlot("Sb", "x"), SSlot("V", "y"), SSlot("S", "z")]
    sh = [SSlot("Sb", "x"), SSlot("V", "y", True, "m"), SSlot("S", "z")]
    return [term(s, dd * (-1j * g), mom=[0], col=[("x", "y", "z")], name="sg_bar0"),
            term(s, dd * (1j * g), mom=[2], col=[("x", "y", "z")], name="sg_bar2"),
            term(sh, np.array(-1j * g), hm=[(0, "m")], col=[("x", "y", "z")], name="sg_hat0"),
            term(sh, np.array(1j * g), hm=[(2, "m")], col=[("x", "y", "z")], name="sg_hat2")]


def scalar_seagull():
    """-g^2 tr([V_M, phibar][V_M, phi]) = -g^2 F_{e y x} F_{e w z} V^y_M phibar^x V^w_M phi^z"""
    s = [SSlot("V", "y"), SSlot("Sb", "x"), SSlot("V", "w"), SSlot("S", "z")]
    sh = [SSlot("V", "y", True, "m"), SSlot("Sb", "x"), SSlot("V", "w", True, "m"), SSlot("S", "z")]
    col = [("_e", "y", "x"), ("_e", "w", "z")]
    return [term(s, -g * g * np.eye(4, dtype=complex), col=col, name="sea_bar", order=1),
            term(sh, np.array(-g * g + 0j), col=col, name="sea_hat", order=1)]


def d_term():
    """-i g tr(phibar [D, phi]) = -i g F_{xyz} phibar^x D^y phi^z"""
    return [term([SSlot("Sb", "x"), SSlot("D", "y"), SSlot("S", "z")], np.array(-1j * g), col=[("x", "y", "z")],
                 name="Dterm")]


def yukawa1():
    """-sqrt2 g eps^{ab} tr(phibar [lambda_a, psi_b]) = F_{xyz} phibar^x Lambda^y_i Y1_ij Psi^z_j"""
    Y = np.zeros((4, 4), dtype=complex)
    Y[:2, :2] = -SQ2 * g * EPS
    return [term([SSlot("Sb", "x"), SSlot("L", "y", sp="G"), SSlot("L", "z", sp="P")], Y, bil=[(1, 2, [])],
                 col=[("x", "y", "z")], name="Y1")]


def yukawa2():
    """-sqrt2 g eps^{ab} tr(psibar_a [lambdabar_b, phi]) = F_{xyz} Psi^x_i Y2_ij Lambda^y_j phi^z"""
    Y = np.zeros((4, 4), dtype=complex)
    Y[2:, 2:] = -SQ2 * g * EPS
    return [term([SSlot("L", "x", sp="P"), SSlot("L", "y", sp="G"), SSlot("S", "z")], Y, bil=[(0, 1, [])],
                 col=[("x", "y", "z")], name="Y2")]


def superpotential(y=1.0, yb=1.0):
    """y tr(F phi phi) + y eps tr(phi psi psi) + ybar tr(Fbar phibar phibar) - ybar eps tr(phibar psibar psibar);
    colour: ordered trace ('T', x, y, z) = tr(t_x t_y t_z)"""
    out = []
    if y:
        out.append(term([SSlot("F", "x"), SSlot("S", "y"), SSlot("S", "z")], np.array(y + 0j), col=[("T", "x", "y", "z")],
                        name="W_Fpp"))
        W = np.zeros((4, 4), dtype=complex); W[:2, :2] = y * EPS
        out.append(term([SSlot("S", "x"), SSlot("L", "y", sp="P"), SSlot("L", "z", sp="P")], W, bil=[(1, 2, [])],
                        col=[("T", "x", "y", "z")], name="W_ppp"))
    if yb:
        out.append(term([SSlot("Fb", "x"), SSlot("Sb", "y"), SSlot("Sb", "z")], np.array(yb + 0j),
                        col=[("T", "x", "y", "z")], name="Wb_Fpp"))
        W = np.zeros((4, 4), dtype=complex); W[2:, 2:] = -yb * EPS
        out.append(term([SSlot("Sb", "x"), SSlot("L", "y", sp="P"), SSlot("L", "z", sp="P")], W, bil=[(1, 2, [])],
                        col=[("T", "x", "y", "z")], name="Wb_ppp"))
    return out


def gauge_terms():
    """Stage 25 cubic pure-gauge vertices, re-tagged with species slots"""
    out = []
    for t in MD.gaugino_gluon().terms + MD.three_gluon().terms + MD.ghost_gluon().terms:
        out.append(retag(t))
    return out


def retag(t, sp_="G"):
    slots = [SSlot(s.f, s.col, s.hat, s.label, sp=sp_ if s.f == "L" else "G") for s in t.slots]
    return T_(slots, t.tensor, t.mom_slots, t.hat_mom, t.bilinears, t.colour, t.name, t.order)


# ------------------------------------------------------------------------------------------------ O(xi) transformations
class RTerm:
    """s Phi = sum of RTerms.  out: 'vec' (tensor's first axis = bar vector index; hat output uses 'OUT' in words/labels),
    'spin' (first axis = 4 components, output hat factor = word . s_0), 'scal' (no output axis).
    slots/tensor/mom/hm/bil/col as in Term (colour uses 'OUT' for the output index)."""

    def __init__(self, out, slots, tensor, mom=(), hm=(), bil=(), col=(), word=(), hat_out=False, order=0, name="",
                 end=None):
        self.end = end              # spin output carried by a field slot of R (index in R.slots), else constant s_0
        self.out, self.slots, self.tensor = out, slots, np.array(tensor, dtype=complex)
        self.mom, self.hm, self.bil, self.col = list(mom), list(hm), list(bil), list(col)
        self.word, self.hat_out, self.order, self.name = list(word), hat_out, order, name


def R_V():
    rows = np.array([1j * (XI4 @ (C4 @ GAM[mu])) for mu in range(4)])          # [mu, j]
    return [RTerm("vec", [SSlot("L", "y")], rows, bil=[("c", 0, [])], col=[("d", "y", "OUT")], name="RV_bar"),
            RTerm("vec", [SSlot("L", "y")], 1j * (XI4 @ (C4 @ G5)), bil=[("c", 0, ["OUT"])], col=[("d", "y", "OUT")],
                  hat_out=True, name="RV_hat")]


def R_L():
    out = [RTerm("spin", [SSlot("D", "y")], XI4, col=[("d", "y", "OUT")], name="RL_D")]
    # linear field strength: -2 i Sigma^{MN} Xi d_M V_N
    t = np.zeros((4, 4, 4), dtype=complex)            # [i, nu (V), mu (mom)]
    for mu in range(4):
        for nu in range(4):
            t[:, nu, mu] = -2j * (SIGMN[mu][nu] @ XI4) * 1j
    out.append(RTerm("spin", [SSlot("V", "y")], t, mom=[0], col=[("d", "y", "OUT")], name="RL_bb"))
    t = np.zeros((4, 4), dtype=complex)                # M = mu bar (mom), N = n hat (V hat): Sigma^{mu n} = 1/2 g^mu g5 (x) G^n
    for mu in range(4):
        t[:, mu] = -2j * (0.5 * GAM[mu] @ G5 @ XI4) * 1j
    out.append(RTerm("spin", [SSlot("V", "y", True, "n")], t, mom=[0], col=[("d", "y", "OUT")], word=["n"], name="RL_bh"))
    t = np.zeros((4, 4), dtype=complex)                # M = m hat (mom), N = nu bar (V): Sigma^{m nu} = -1/2 g^nu g5 (x) G^m
    for nu in range(4):
        t[:, nu] = -2j * (-0.5 * GAM[nu] @ G5 @ XI4) * 1j
    out.append(RTerm("spin", [SSlot("V", "y")], t, hm=[(0, "m")], col=[("d", "y", "OUT")], word=["m"], name="RL_hb"))
    for wd, sgn in ((["m", "n"], 1), (["n", "m"], -1)):  # Sigma^{mn} = 1/4 (G^m G^n - G^n G^m)
        out.append(RTerm("spin", [SSlot("V", "y", True, "n")], -2j * 0.25 * sgn * XI4 * 1j, hm=[(0, "m")],
                         col=[("d", "y", "OUT")], word=wd, name="RL_hh"))
    # nonlinear: -i Sigma^{MN} Xi g [V_M, V_N] = -i g Sigma^{MN} Xi F_{OUT y z} V^y_M V^z_N
    t = np.zeros((4, 4, 4), dtype=complex)
    for mu in range(4):
        for nu in range(4):
            t[:, mu, nu] = -1j * g * (SIGMN[mu][nu] @ XI4)
    out.append(RTerm("spin", [SSlot("V", "y"), SSlot("V", "z")], t, col=[("OUT", "y", "z")], order=1, name="RL_nl_bb"))
    t = np.zeros((4, 4), dtype=complex)
    for mu in range(4):
        t[:, mu] = -1j * g * (0.5 * GAM[mu] @ G5 @ XI4)
    out.append(RTerm("spin", [SSlot("V", "y"), SSlot("V", "z", True, "n")], t, col=[("OUT", "y", "z")], word=["n"],
                     order=1, name="RL_nl_bh"))
    t = np.zeros((4, 4), dtype=complex)
    for nu in range(4):
        t[:, nu] = -1j * g * (-0.5 * GAM[nu] @ G5 @ XI4)
    out.append(RTerm("spin", [SSlot("V", "y", True, "m"), SSlot("V", "z")], t, col=[("OUT", "y", "z")], word=["m"],
                     order=1, name="RL_nl_hb"))
    for wd, sgn in ((["m", "n"], 1), (["n", "m"], -1)):
        out.append(RTerm("spin", [SSlot("V", "y", True, "m"), SSlot("V", "z", True, "n")], -1j * g * 0.25 * sgn * XI4,
                         col=[("OUT", "y", "z")], word=wd, order=1, name="RL_nl_hh"))
    return out


def R_slash(Xi, field, sp_, name):
    """Xi^T C_d gamma^M nabla_M Field  (scalar output), Field = Lambda or Psi"""
    rows = np.array([1j * (Xi @ (C4 @ GAM[mu])) for mu in range(4)]).T         # [j, mu]
    hat = 1j * (Xi @ (C4 @ G5))
    out = [RTerm("scal", [SSlot("L", "y", sp=sp_)], rows, mom=[0], bil=[("c", 0, [])], col=[("d", "y", "OUT")],
                 name=name + "_bar"),
           RTerm("scal", [SSlot("L", "y", sp=sp_)], hat, hm=[(0, "m")], bil=[("c", 0, ["m"])], col=[("d", "y", "OUT")],
                 name=name + "_hat")]
    rows_nl = np.array([g * (Xi @ (C4 @ GAM[mu])) for mu in range(4)])        # [mu, j]
    out.append(RTerm("scal", [SSlot("V", "v"), SSlot("L", "y", sp=sp_)], rows_nl, bil=[("c", 1, [])],
                     col=[("OUT", "v", "y")], order=1, name=name + "_nl_bar"))
    out.append(RTerm("scal", [SSlot("V", "v", True, "m"), SSlot("L", "y", sp=sp_)], g * (Xi @ (C4 @ G5)),
                     bil=[("c", 1, ["m"])], col=[("OUT", "v", "y")], order=1, name=name + "_nl_hat"))
    return out


def R_D():
    return R_slash(XI_D, "L", "G", "RD")


def R_Fb():
    out = R_slash(XI_FB, "L", "P", "RFb")
    out.append(RTerm("scal", [SSlot("L", "y", sp="G"), SSlot("Sb", "z")], -2j * g * np.array([XI_UP[0], XI_UP[1], 0, 0]),
                     bil=[("c", 0, [])], col=[("OUT", "y", "z")], order=1, name="RFb_yuk"))
    return out


def R_phi():
    return [RTerm("scal", [SSlot("L", "y", sp="P")], R_PHI, bil=[("c", 0, [])], col=[("d", "y", "OUT")], name="Rphi")]


def R_P():
    out = [RTerm("spin", [SSlot("F", "y")], V_F, col=[("d", "y", "OUT")], name="RP_F")]
    t = np.array([1j * (GAM[mu] @ XI_PHI) for mu in range(4)]).T                # [i, mu]
    out.append(RTerm("spin", [SSlot("Sb", "y")], t, mom=[0], col=[("d", "y", "OUT")], name="RP_bar"))
    out.append(RTerm("spin", [SSlot("Sb", "y")], 1j * (G5 @ XI_PHI), hm=[(0, "m")], col=[("d", "y", "OUT")], word=["m"],
                     name="RP_hat"))
    t = np.array([g * (GAM[mu] @ XI_PHI) for mu in range(4)]).T                 # [i, mu]
    out.append(RTerm("spin", [SSlot("V", "v"), SSlot("Sb", "y")], t, col=[("OUT", "v", "y")], order=1, name="RP_nl_bar"))
    out.append(RTerm("spin", [SSlot("V", "v", True, "m"), SSlot("Sb", "y")], g * (G5 @ XI_PHI), col=[("OUT", "v", "y")],
                     word=["m"], order=1, name="RP_nl_hat"))
    return out


def R_of(slot):
    f, sp_ = slot.f, species(slot)
    if f == "V":
        return R_V()
    if f == "L":
        return R_L() if sp_ == "G" else R_P()
    if f == "D":
        return R_D()
    if f == "S":
        return R_phi()
    if f == "Fb":
        return R_Fb()
    return []           # phibar, F, ghosts: no O(xi) transformation


# ------------------------------------------------------------------------------------------------ Delta = s_d S
_uid = itertools.count()


def substitute(T, j, R, convention="left"):
    """T with slot j replaced by the RTerm R (s acting on slot j).  Returns a list of Terms."""
    uid = next(_uid)
    sj = T.slots[j]
    # sign: odd derivation from the left
    nodd = sum(B.PARITY[s.f] for s in T.slots[:j])
    sign = (-1) ** nodd
    if convention == "right":
        nodd_r = sum(B.PARITY[s.f] for s in T.slots[j + 1:])
        sign = (-1) ** nodd_r
    # rename R's slot colours/labels
    rc = {s.col: f"r{uid}{s.col}" for s in R.slots}
    rl = {}
    for s in R.slots:
        if s.label is not None:
            rl[s.label] = f"r{uid}{s.label}"
    for _, l in R.hm:
        rl.setdefault(l, f"r{uid}{l}")
    for w in R.word:
        if w != "OUT":
            rl.setdefault(w, f"r{uid}{w}")
    for a, b, ws in R.bil:
        for w in ws:
            if w != "OUT":
                rl.setdefault(w, f"r{uid}{w}")
    if sj.hat:
        rl["OUT"] = sj.label
    dummy = f"_s{uid}"
    newslots = list(T.slots[:j]) + [SSlot(s.f, rc[s.col], s.hat, rl.get(s.label, s.label), sp=species(s)) for s in R.slots] \
        + list(T.slots[j + 1:])
    nR = len(R.slots)
    shift = lambda k: k if k < j else (k + nR - 1)
    # tensor bookkeeping: T axes = [bar slots..., mom...]; position of slot j's bar axis
    Tbar = [k for k, s in enumerate(T.slots) if s.axis()]
    Rbar = [k for k, s in enumerate(R.slots) if s.axis()]
    nTb, nTm = len(Tbar), len(T.mom_slots)
    Tt = T.tensor
    # contract slot j's axis with R's output axis
    if sj.axis():
        aj = Tbar.index(j)
        if R.out == "vec":
            if R.hat_out:
                return []           # hat R into a bar slot: not this branch
            Rt = R.tensor           # [OUT, Rbar..., Rmom...]
        else:
            Rt = R.tensor           # spin: [OUT(4), ...]
        X = np.tensordot(Tt, Rt, axes=([aj], [0]))      # axes: T without aj, then R rest
        T_rest_bar = [k for k in Tbar if k != j]
    else:
        if R.out == "vec":
            if not (sj.hat and R.hat_out):
                return []
        elif R.out == "spin":
            raise ValueError("spinor slot without axis")
        X = np.multiply.outer(Tt, R.tensor)
        T_rest_bar = list(Tbar)
    # current axes order of X: [T_rest_bar..., T mom..., R bar..., R mom...]
    # target: new bar slots in new slot order, then mom axes (T mom first, then R mom)
    new_bar_slots = [k for k, s in enumerate(newslots) if s.axis()]
    lab = []
    for k in T_rest_bar:
        lab.append(("bar", shift(k)))
    for m in range(nTm):
        lab.append(("Tm", m))
    for k in Rbar:
        lab.append(("bar", j + k))
    for m in range(len(R.mom)):
        lab.append(("Rm", m))
    target = [("bar", k) for k in new_bar_slots] + [("Tm", m) for m in range(nTm)] + [("Rm", m) for m in range(len(R.mom))]
    X = np.transpose(X, [lab.index(t) for t in target])
    # momenta: T mom referencing slot j -> sum over R slots
    tm_choices = []
    for m, k in enumerate(T.mom_slots):
        if k == j:
            tm_choices.append([j + r for r in range(nR)])
        else:
            tm_choices.append([shift(k)])
    th_choices = []
    for (k, l) in T.hat_mom:
        if k == j:
            th_choices.append([(j + r, l) for r in range(nR)])
        else:
            th_choices.append([(shift(k), l)])
    Rmom = [j + k for k in R.mom]
    Rhm = [(j + k, rl.get(l, l)) for k, l in R.hm]
    # bilinears
    bil = []
    extra_sign = 1
    for a, b, w in T.bilinears:
        if (a == j or b == j) and getattr(R, "end", None) is not None:
            assert R.out == "spin"
            e = j + R.end
            if a == j:
                bil.append((e, "c" if b == "c" else shift(b), list(w)))
            else:
                bil.append(("c" if a == "c" else shift(a), e, list(w)))
        elif a == j or b == j:
            assert R.out == "spin"
            w2 = [rl.get(x, x) for x in R.word]
            if a == j:
                other = "c" if b == "c" else shift(b)
                bil.append(("c", other, list(reversed(w2)) + list(w)))
                extra_sign *= (-1) ** len(w2)
            else:
                other = "c" if a == "c" else shift(a)
                bil.append((other, "c", list(w) + w2))
        else:
            bil.append(("c" if a == "c" else shift(a), "c" if b == "c" else shift(b), list(w)))
    for a, b, w in R.bil:
        bil.append(("c" if a == "c" else j + a, "c" if b == "c" else j + b, [rl.get(x, x) for x in w]))
    # colour
    def mt(x):
        return dummy if x == sj.col else x
    col = [tuple(mt(x) for x in c) for c in T.colour]
    for c in R.col:
        col.append(tuple(dummy if x == "OUT" else rc.get(x, x) for x in c))
    out = []
    for tm in itertools.product(*tm_choices):
        for th in itertools.product(*th_choices):
            out.append(T_(newslots, X * sign * extra_sign, list(tm) + Rmom, list(th) + Rhm, bil, col,
                          name=f"s[{T.name}@{j}:{R.name}]", order=T.order + R.order))
    return out


def delta(terms_quad, terms_cubic, convention="left", keep_order=1):
    """cubic part of s_d S: s_lin on cubic terms + s_nl on quadratic terms"""
    out = []
    for T in terms_cubic:
        for j, s in enumerate(T.slots):
            for R in R_of(s):
                if R.order == 0:
                    out += substitute(T, j, R, convention)
    for T in terms_quad:
        for j, s in enumerate(T.slots):
            for R in R_of(s):
                if R.order == 1:
                    out += substitute(T, j, R, convention)
    return [t for t in out if len(t.slots) == 3]


def scalar_kinetic():
    """-d_M phibar d_M phi = p(phibar).p(phi) phibar phi"""
    s = [SSlot("Sb", "x"), SSlot("S", "y")]
    return [term(s, np.eye(4, dtype=complex), mom=[0, 1], col=[("d", "x", "y")], name="kin_phi_bar"),
            term(s, np.array(1.0 + 0j), hm=[(0, "m"), (1, "m")], col=[("d", "x", "y")], name="kin_phi_hat")]


def free_variation(quad):
    """s_lin of the quadratic action: list of two-field Terms (must cancel)"""
    out = []
    for T in quad:
        for j, s in enumerate(T.slots):
            for R in R_of(s):
                if R.order == 0:
                    out += substitute(T, j, R, "left")
    return out


def canonical_two_point(terms, ntest=3, seed=1):
    """evaluate two-field terms at random bar momenta (p, -p); hat structure reduced to a canonical form
    (bilinear with the constant end first, momentum letters of slot 1 -> -slot 0, Gamma.p Gamma.p = s p^2)"""
    rng = np.random.default_rng(seed)
    ps = [rng.normal(size=4) + 1j * rng.normal(size=4) for _ in range(ntest)]
    acc = defaultdict(lambda: 0)
    for T in terms:
        assert len(T.slots) == 2
        key_f = tuple((s.f, species(s)) for s in T.slots)
        order = [0, 1]
        sgn = 1
        if key_f[0] > key_f[1]:
            order = [1, 0]
            if B.PARITY[T.slots[0].f] and B.PARITY[T.slots[1].f]:
                sgn = -1
        remap = {order[0]: 0, order[1]: 1, "c": "c"}
        lab_slots = defaultdict(list)
        for k, l in T.hat_mom:
            lab_slots[l].append(k)
        in_words = {x for _, _, w in T.bilinears for x in w}
        p2 = 0
        # scalar products of hat momenta not in words
        for l, ks in lab_slots.items():
            if l in in_words:
                continue
            assert len(ks) == 2, (T.name, l, ks)
            p2 += 1
            if ks[0] != ks[1]:
                sgn *= -1                      # p_0 . p_1 = -p_0^2
        bil_keys = []
        for a, b, w in T.bilinears:
            letters = []
            for x in w:
                ks = lab_slots.get(x, [])
                assert len(ks) == 1, (T.name, x)
                if ks[0] != order[0]:
                    sgn *= -1
                letters.append("p")
            # reduce p p -> s p^2
            while len(letters) >= 2:
                letters = letters[2:]
                p2 += 1
                sgn *= B.S_CLIFF
            a2, b2 = remap.get(a, a), remap.get(b, b)
            if b2 == "c" and a2 != "c":
                a2, b2 = b2, a2
                sgn *= (-1) ** len(letters)
            bil_keys.append((a2, b2, tuple(letters)))
        key = (tuple(key_f[i] for i in order), tuple(sorted(map(str, bil_keys))), p2)
        vals = []
        for p in ps:
            moms = [p, -p] if order == [0, 1] else [-p, p]
            X = T.tensor
            nb = sum(1 for s in T.slots if s.axis())
            for k in T.mom_slots:
                X = np.tensordot(X, moms[k], axes=([nb], [0]))
            bar = [k for k, s in enumerate(T.slots) if s.axis()]
            if order == [1, 0] and len(bar) == 2:
                X = X.T
            vals.append(X * sgn)
        acc[key] = acc[key] + np.array(vals)
    return {k: float(np.abs(v).max()) for k, v in acc.items()}
