#!/usr/bin/env python3
"""Stage 26 (chiral): N=1 SYM + chiral multiplets in arbitrary (complex) representations, BMHV, Majorana form.

Matter species m (chiral multiplet in representation rho_m, engine convention nabla = d + g V rho):
  Psi_m = (psi_+^I, psi_-^I, psibar_{+dot, I}, psibar_{-dot, I}) with a single index name per slot; the left block
  transforms with rho, the right block with -rho^T.
Regularization (the gamma_5 choice):
  * kinetic term fully d-dimensional, 1/2 Psi^T (C_d gamma^M (x) delta_IJ) d_M Psi.  Its hat part pairs psi^I with psi^I
    (and psibar_I with psibar_I) through delta_IJ, which is gauge invariant only for real rho;
  * barred gauge coupling chiral: g psibar_x rho(y)_{xz} sigmabar V^y psi^z (right block x, left block z);
  * hat gauge coupling with the antisymmetric part rho_A only (the symmetric part drops out of a Majorana form):
    1/2 g Psi^T (C gamma5 (x) C_hat Gamma^m) Vhat^y rho_A(y) Psi;
  so BRST is broken by Delta_BRST proportional to rho_S = (rho + rho^T)/2.
  * matter SUSY transformations continued four-dimensionally with chiral projectors (gauge covariant, s_d^2 = 0):
      s phi = -i sqrt2 xi^a psi_a,  s psi_a = -i sqrt2 xi_a F,  s psibar = sqrt2 xi sigmabar^mu nabla_mu phibar,
      s Fbar = Xi_Fb^T C gammabar^mu nabla_mu Psi + 2 i g xi^a lambda_a^y phibar_k rho(y)_{k .},   s phibar = s F = 0;
    the gaugino sector keeps the Stage 25 continuation.  Delta_SUSY then has quadratic (hat kinetic) and cubic parts.
Colour factors: F triples (adjoint), ('r', m, a, I, J) = rho_m(a)_{IJ}, ('rA', m, a, I, J) = rho_A, ('d', x, y).
"""
import itertools, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[1] / "stage25"))
import bmhv as B
import model as MD
import mmodel as MM

g = 1.0
SQ2 = np.sqrt(2.0)
C4, GAM, G5, XI4 = MD.C4, MD.GAM, MD.G5, MD.XI
EPS = MM.EPS
SSlot, RTerm, term = MM.SSlot, MM.RTerm, MM.term
L_BLK, R_BLK = [0, 1], [2, 3]


def matter_types():
    return {"S", "Sb", "F", "Fb"}


def can_line(a, b):
    if a.f == "V" and b.f == "V":
        return a.hat == b.hat
    if a.f == "L" and b.f == "L":
        return MM.species(a) == MM.species(b)
    pair = {a.f, b.f}
    if pair in ({"S", "Sb"}, {"F", "Fb"}):
        return MM.species(a) == MM.species(b)
    return pair == {"c", "cb"} or (a.f == "D" and b.f == "D")


B.can_line = can_line
MM.can_line = can_line
_R_OF_GAUGE = MM.R_of


def blk(M, rows, cols):
    out = np.zeros_like(M)
    for i in rows:
        for j in cols:
            out[i, j] = M[i, j]
    return out


# ------------------------------------------------------------------------------------------------ vertices
def kinetic_P(m):
    return MM.kinetic_spinor(m)


def kinetic_phi(m):
    s = [SSlot("Sb", "x", sp=m), SSlot("S", "y", sp=m)]
    return [term(s, np.eye(4, dtype=complex), mom=[0, 1], col=[("d", "x", "y")], name=f"kphi_{m}_bar"),
            term(s, np.array(1.0 + 0j), hm=[(0, "m"), (1, "m")], col=[("d", "x", "y")], name=f"kphi_{m}_hat")]


def FbF(m):
    return [term([SSlot("Fb", "x", sp=m), SSlot("F", "y", sp=m)], np.array(1.0 + 0j), col=[("d", "x", "y")],
                 name=f"FbF_{m}")]


def gauge_P(m):
    P = lambda c: SSlot("L", c, sp=m)
    T = np.zeros((4, 4, 4), dtype=complex)                       # [i, mu, j]
    for mu in range(4):
        T[:, mu, :] = g * blk(C4 @ GAM[mu], R_BLK, L_BLK)
    bar = term([P("x"), SSlot("V", "y"), P("z")], T, bil=[(0, 2, [])], col=[("r", m, "y", "x", "z")], name=f"Pg_{m}_bar")
    hat = term([P("x"), SSlot("V", "y", True, "m"), P("z")], 0.5 * g * (C4 @ G5), bil=[(0, 2, ["m"])],
               col=[("rA", m, "y", "x", "z")], name=f"Pg_{m}_hat")
    return [bar, hat]


def gauge_phi(m):
    dd = np.eye(4, dtype=complex)
    s = [SSlot("Sb", "x", sp=m), SSlot("V", "y"), SSlot("S", "z", sp=m)]
    sh = [SSlot("Sb", "x", sp=m), SSlot("V", "y", True, "m"), SSlot("S", "z", sp=m)]
    c = [("r", m, "y", "x", "z")]
    return [term(s, dd * (-1j * g), mom=[0], col=c, name=f"sg_{m}_b0"),
            term(s, dd * (1j * g), mom=[2], col=c, name=f"sg_{m}_b2"),
            term(sh, np.array(-1j * g), hm=[(0, "m")], col=c, name=f"sg_{m}_h0"),
            term(sh, np.array(1j * g), hm=[(2, "m")], col=c, name=f"sg_{m}_h2")]


def seagull_phi(m):
    s = [SSlot("V", "y"), SSlot("Sb", "x", sp=m), SSlot("V", "w"), SSlot("S", "z", sp=m)]
    sh = [SSlot("V", "y", True, "m"), SSlot("Sb", "x", sp=m), SSlot("V", "w", True, "m"), SSlot("S", "z", sp=m)]
    c = [("r", m, "y", "x", "_k"), ("r", m, "w", "_k", "z")]
    return [term(s, g * g * np.eye(4, dtype=complex), col=c, name=f"sea_{m}_bar"),
            term(sh, np.array(g * g + 0j), col=c, name=f"sea_{m}_hat")]


def dterm(m):
    return [term([SSlot("Sb", "x", sp=m), SSlot("D", "y"), SSlot("S", "z", sp=m)], np.array(-1j * g),
                 col=[("r", m, "y", "x", "z")], name=f"Dt_{m}")]


def yukawa1(m):
    Y = np.zeros((4, 4), dtype=complex); Y[:2, :2] = -SQ2 * g * EPS
    return [term([SSlot("Sb", "x", sp=m), SSlot("L", "y", sp="G"), SSlot("L", "z", sp=m)], Y, bil=[(1, 2, [])],
                 col=[("r", m, "y", "x", "z")], name=f"Y1_{m}")]


def yukawa2(m):
    Y = np.zeros((4, 4), dtype=complex); Y[2:, 2:] = -SQ2 * g * EPS
    return [term([SSlot("L", "x", sp=m), SSlot("L", "y", sp="G"), SSlot("S", "z", sp=m)], Y, bil=[(0, 1, [])],
                 col=[("r", m, "y", "x", "z")], name=f"Y2_{m}")]


# ------------------------------------------------------------------------------------------------ O(xi) and BRST
def R_susy_phi(m):
    return [RTerm("scal", [SSlot("L", "y", sp=m)], MM.R_PHI, bil=[("c", 0, [])], col=[("d", "y", "OUT")], name="Rphi")]


def R_susy_P(m):
    out = [RTerm("spin", [SSlot("F", "y", sp=m)], MM.V_F, col=[("d", "y", "OUT")], name="RP_F")]
    t = np.array([1j * (GAM[mu] @ MM.XI_PHI) for mu in range(4)]).T                 # [i, mu]   (barred only)
    out.append(RTerm("spin", [SSlot("Sb", "y", sp=m)], t, mom=[0], col=[("d", "y", "OUT")], name="RP_bar"))
    t = np.array([-g * (GAM[mu] @ MM.XI_PHI) for mu in range(4)]).T                 # -g phibar_k V^v rho(v)_{k OUT}
    out.append(RTerm("spin", [SSlot("V", "v"), SSlot("Sb", "y", sp=m)], t, col=[("r", m, "v", "y", "OUT")], order=1,
                     name="RP_nl_bar"))
    return out


def R_susy_Fb(m):
    rows = np.array([1j * (MM.XI_FB @ (C4 @ GAM[mu])) for mu in range(4)]).T       # [j, mu]  (barred only)
    out = [RTerm("scal", [SSlot("L", "y", sp=m)], rows, mom=[0], bil=[("c", 0, [])], col=[("d", "y", "OUT")],
                 name="RFb_bar")]
    rows_nl = np.array([-g * (MM.XI_FB @ (C4 @ GAM[mu])) for mu in range(4)])       # [mu, j]: -g psibar_k V rho_{k OUT}
    out.append(RTerm("scal", [SSlot("V", "v"), SSlot("L", "y", sp=m)], rows_nl, bil=[("c", 1, [])],
                     col=[("r", m, "v", "y", "OUT")], order=1, name="RFb_nl_bar"))
    out.append(RTerm("scal", [SSlot("L", "y", sp="G"), SSlot("Sb", "z", sp=m)],
                     2j * g * np.array([MM.XI_UP[0], MM.XI_UP[1], 0, 0]), bil=[("c", 0, [])],
                     col=[("r", m, "y", "z", "OUT")], order=1, name="RFb_yuk"))
    return out


def R_susy(slot):
    f, sp_ = slot.f, MM.species(slot)
    if f in ("V", "D") or (f == "L" and sp_ == "G"):
        return _R_OF_GAUGE(slot)
    if f == "L":
        return R_susy_P(sp_)
    if f == "S":
        return R_susy_phi(sp_)
    if f == "Fb":
        return R_susy_Fb(sp_)
    return []


def R_brst(slot):
    """BRST transformations (no xi): V -> nabla c, matter -> -g c rho (left) / +g c rho^T (right, dual)"""
    f, sp_ = slot.f, MM.species(slot)
    if f == "V":
        T = np.eye(4, dtype=complex) * 1j                                         # [OUT mu, mom nu]
        out = [RTerm("vec", [SSlot("c", "y")], T, mom=[0], col=[("d", "y", "OUT")], name="RB_V_lin"),
               RTerm("vec", [SSlot("c", "y")], np.array(1j), hm=[(0, "OUT")], col=[("d", "y", "OUT")], hat_out=True,
                     name="RB_V_lin_hat"),
               RTerm("vec", [SSlot("V", "v"), SSlot("c", "y")], g * np.eye(4, dtype=complex), col=[("OUT", "v", "y")],
                     order=1, name="RB_V_nl"),
               RTerm("vec", [SSlot("V", "v", True, "OUT"), SSlot("c", "y")], np.array(g + 0j), col=[("OUT", "v", "y")],
                     hat_out=True, order=1, name="RB_V_nl_hat")]
        return out
    if f == "L" and sp_ != "G":
        TL = np.zeros((4, 4), dtype=complex); TR = np.zeros((4, 4), dtype=complex)
        for i in L_BLK:
            TL[i, i] = -g
        for i in R_BLK:
            TR[i, i] = g
        return [RTerm("spin", [SSlot("c", "y"), SSlot("L", "z", sp=sp_)], TL, col=[("r", sp_, "y", "OUT", "z")],
                      order=1, end=1, name="RB_P_L"),
                RTerm("spin", [SSlot("c", "y"), SSlot("L", "z", sp=sp_)], TR, col=[("r", sp_, "y", "z", "OUT")],
                      order=1, end=1, name="RB_P_R")]
    return []


def delta(quad, cubic, Rfun, keep=(2, 3), quad_lin=None, threshold=1e-14):
    """s_d S restricted to the transformation Rfun: s_lin on cubic and on quad_lin (the quadratic terms whose free
    variation is not exactly zero in d dimensions), s_nl on quad"""
    out = []
    quad_lin = [] if quad_lin is None else quad_lin
    if True:
        for T in cubic:
            for j, s in enumerate(T.slots):
                for R in Rfun(s):
                    if R.order == 0:
                        out += MM.substitute(T, j, R, "left")
        for T in quad:
            for j, s in enumerate(T.slots):
                for R in Rfun(s):
                    if R.order == 1:
                        out += MM.substitute(T, j, R, "left")
        for T in quad_lin:
            for j, s in enumerate(T.slots):
                for R in Rfun(s):
                    if R.order == 0:
                        out += MM.substitute(T, j, R, "left")
    if threshold is None:
        return [t for t in out if len(t.slots) in keep and t.tensor.any()]
    return [t for t in out if len(t.slots) in keep and np.abs(t.tensor).max() > threshold]


def species_terms(m):
    return dict(quad=kinetic_P(m) + kinetic_phi(m) + FbF(m),
                cubic=gauge_P(m) + gauge_phi(m) + dterm(m) + yukawa1(m) + yukawa2(m))


def build(species):
    """vertex sets and breaking insertions for the given matter species"""
    zero = lambda ts: [B.Term(t.slots, t.tensor, t.mom_slots, t.hat_mom, t.bilinears, t.colour, t.name, 0) for t in ts]
    GG = B.Vertex("gg", [MM.retag(t) for t in MD.gaugino_gluon().terms], 1)
    G3 = B.Vertex("3g", [MM.retag(t) for t in MD.three_gluon().terms], 1)
    GH = B.Vertex("gh", [MM.retag(t) for t in MD.ghost_gluon().terms], 1)
    MIX = B.Vertex("mix", [MM.retag(t) for t in MD.mixing().terms], 0)
    verts = [GG, G3, GH]
    quad = MM.kinetic_spinor("G") + MM.DD()
    cubic = GG.terms + G3.terms
    quad_b, cubic_b, quad_m = [], [], []
    for m in species:
        st = species_terms(m)
        quad += st["quad"]; cubic += st["cubic"]; quad_m += st["quad"]
        quad_b += kinetic_P(m); cubic_b += gauge_P(m)
        verts += [B.Vertex(f"Pg_{m}", gauge_P(m), 1), B.Vertex(f"sg_{m}", gauge_phi(m), 1),
                  B.Vertex(f"sea_{m}", zero(seagull_phi(m)), 2), B.Vertex(f"Dt_{m}", dterm(m), 1),
                  B.Vertex(f"Y1_{m}", yukawa1(m), 1), B.Vertex(f"Y2_{m}", yukawa2(m), 1)]
    # the gauge-sector free action is s_d-invariant exactly (Stage 25 continuation); the matter one is not
    ds = delta(quad, cubic, R_susy, quad_lin=quad_m)
    db = delta(quad_b, cubic_b, R_brst, keep=(3,), quad_lin=quad_b)
    D2 = [t for t in ds if len(t.slots) == 2]
    D3 = [t for t in ds if len(t.slots) == 3]
    return dict(verts=verts, MIX=MIX,
                DS2=B.Vertex("DeltaS2", zero(D2), 0), DS3=B.Vertex("DeltaS3", zero(D3), 1),
                DB=B.Vertex("DeltaB", zero(db), 1))
