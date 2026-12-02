#!/usr/bin/env python3
"""Stage 36 / Ch3-1, Ch3-4: the author's single-Majorana chiral-gamma_5 BMHV scheme (Definition def:bmhv-general of
article_current/sec3_dr_oneloop.tex), with NO sterile partners.

One matter species P in an arbitrary unitary representation rho (engine convention nabla = d + g V rho, t = i rho;
colour kept symbolic).  Psi^I = (psi_a^I, delta^{IJ} psibar^{da}_J): one index name per slot; the left block
transforms with rho, the right block with -rho^T.

  * fermion kinetic term  1/2 Psi^T C_d gamma^M d_M Psi  with the colour pairing delta_{IJ} in BOTH the barred and the
    hat part (eq:bmhv-majorana-gamma5, second line): the hat part pairs psi^I with psi^J through delta_{IJ};
  * barred gauge coupling chiral (left block rho, right block -rho^T): eq:bmhv-chiral-cov;
  * NO hat gauge coupling of Psi by default; option hat_gluon=True adds the antisymmetric hat coupling of
    lem:bmhv-general(b), 1/2 g Psi^T (C gamma5 (x) C_hat Gamma^m) Vhat^y rho_A(y) Psi, rho_A = (rho - rho^T)/2;
  * scalars: d-dimensional covariant kinetic term (bar and hat gauge field), seagull, D-term; Yukawas and
    superpotential four-dimensional (chiral projectors);
  * BRST:  s Psi = -g c rho (left) / + g c rho^T (right),  s V_M = nabla_M c (bar and hat);  scalars exact (omitted);
  * O(xi) SUSY continued with d-dimensional gamma^M as in eq:bmhv-majorana-susy:
        s Psi  = Xi_F F + gamma^M Xi_phi (nabla_M phibar)   [hat part included; nabla-hat phibar carries Vhat]
        s Fbar = Xi_Fb^T C_d gamma^M (nabla_M Psi) + 2 i g ...   [hat part: plain d-hat Psi, no Vhat]
    (option susy4=True: barred-only continuation of the earlier stage26/chiral/cmodel.py, for comparison).
The gauge multiplet is the Stage 25 continuation (unchanged).  Delta_SUSY = s_d S_d (O(xi)), Delta_BRST = s_d S_d (O(xi^0)).
"""
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for p in (ROOT / "stage25", ROOT / "stage26", ROOT / "stage26" / "chiral"):
    sys.path.insert(0, str(p))
import bmhv as B
import model as MD
import mmodel as MM
import cmodel as CM
import cring as CR
import mring as MR
import fp as FP

C4, GAM, G5 = MD.C4, MD.GAM, MD.G5
SSlot, RTerm, term = MM.SSlot, MM.RTerm, MM.term
g = CM.g
EPS = MM.EPS


def can_line(a, b):
    """single Majorana field per species: Psi-Psi lines carry the full d-dimensional propagator (bar and hat)"""
    if a.f == "V" and b.f == "V":
        return a.hat == b.hat
    if a.f == "L" and b.f == "L":
        return MM.species(a) == MM.species(b)
    pair = {a.f, b.f}
    if pair in ({"S", "Sb"}, {"F", "Fb"}):
        return MM.species(a) == MM.species(b)
    return pair == {"c", "cb"} or (a.f == "D" and b.f == "D")


for _mod in (B, MM, CM):
    _mod.can_line = can_line


class MajRing(CR.ColourMixin, MR.MatterMixin, FP.FPRing):
    """Feynman-parameter ring, symbolic colour, full d-dimensional Majorana matter propagator (no sterile partner)"""
    pass


# ------------------------------------------------------------------------------------------------ action
def kinetic_P(m):
    return MM.kinetic_spinor(m)                         # [bar, hat], colour delta_{IJ} between the two Psi slots


def gauge_P(m, hat_gluon=False):
    bar, hat = CM.gauge_P(m)                            # bar: chiral rho / -rho^T ;  hat: rho_A only
    return [bar, hat] if hat_gluon else [bar]


def superpotential(m, y=True, yb=True):
    """W = y_{IJK} phi phi phi / 6, Wbar = ybar^{IJK} phibar phibar phibar / 6 (Stage 26 adjoint vertices with
    tr(t t t) -> 1/2 y (symmetric)); identical to stage26/chiral/smodel.superpotential"""
    out = []
    if y:
        out.append(term([SSlot("F", "x", sp=m), SSlot("S", "y", sp=m), SSlot("S", "z", sp=m)], np.array(0.5 + 0j),
                        col=[("Y", "x", "y", "z")], name="W_Fpp"))
        W = np.zeros((4, 4), dtype=complex); W[:2, :2] = 0.5 * EPS
        out.append(term([SSlot("S", "x", sp=m), SSlot("L", "y", sp=m), SSlot("L", "z", sp=m)], W, bil=[(1, 2, [])],
                        col=[("Y", "x", "y", "z")], name="W_ppp"))
    if yb:
        out.append(term([SSlot("Fb", "x", sp=m), SSlot("Sb", "y", sp=m), SSlot("Sb", "z", sp=m)], np.array(0.5 + 0j),
                        col=[("Yb", "x", "y", "z")], name="Wb_Fpp"))
        W = np.zeros((4, 4), dtype=complex); W[2:, 2:] = -0.5 * EPS
        out.append(term([SSlot("Sb", "x", sp=m), SSlot("L", "y", sp=m), SSlot("L", "z", sp=m)], W, bil=[(1, 2, [])],
                        col=[("Yb", "x", "y", "z")], name="Wb_ppp"))
    return out


# ------------------------------------------------------------------------------------------------ O(xi) transformations
def R_susy_P(m, susy4=False):
    """s Psi = Xi_F F + gamma^M Xi_phi nabla_M phibar  (right block, colour delta^{IJ} phibar_J)"""
    out = CM.R_susy_P(m)                                 # RP_F, RP_bar, RP_nl_bar
    if not susy4:
        out.append(RTerm("spin", [SSlot("Sb", "y", sp=m)], 1j * (G5 @ MM.XI_PHI), hm=[(0, "m")],
                         col=[("d", "y", "OUT")], word=["m"], name="RP_hat"))
        # nabla-hat phibar = d-hat phibar - g phibar Vhat rho   (same sign structure as RP_nl_bar)
        out.append(RTerm("spin", [SSlot("V", "v", True, "m"), SSlot("Sb", "y", sp=m)], -g * (G5 @ MM.XI_PHI),
                         col=[("r", m, "v", "y", "OUT")], word=["m"], order=1, name="RP_nl_hat"))
    return out


def R_susy_Fb(m, susy4=False):
    """s Fbar = Xi_Fb^T C_d gamma^M nabla_M Psi + 2 i g ... ; the hat derivative of Psi is plain (author's convention)"""
    out = CM.R_susy_Fb(m)                                # RFb_bar, RFb_nl_bar, RFb_yuk
    if not susy4:
        out.append(RTerm("scal", [SSlot("L", "y", sp=m)], 1j * (MM.XI_FB @ (C4 @ G5)), hm=[(0, "m")],
                         bil=[("c", 0, ["m"])], col=[("d", "y", "OUT")], name="RFb_hat"))
    return out


def make_R_susy(susy4=False):
    def R_susy(slot):
        f, sp_ = slot.f, MM.species(slot)
        if f in ("V", "D") or (f == "L" and sp_ == "G"):
            return MM.R_of(slot)
        if f == "L":
            return R_susy_P(sp_, susy4)
        if f == "S":
            return CM.R_susy_phi(sp_)
        if f == "Fb":
            return R_susy_Fb(sp_, susy4)
        return []
    return R_susy


R_brst = CM.R_brst


def tagged_vertices(name, terms, order):
    """split a list of Delta terms into vertices by originating action term (for per-diagram bookkeeping)"""
    groups = {}
    for t in terms:
        src = t.name.split("@")[0].lstrip("s[")
        groups.setdefault(src, []).append(t)
    return [B.Vertex(f"{name}[{k}]", v, order) for k, v in sorted(groups.items())]


def build(species=("P",), hat_gluon=False, susy4=False, with_w=True, keep_ds=(2, 3), keep_db=(3,)):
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
        qm = kinetic_P(m) + CM.kinetic_phi(m) + CM.FbF(m)
        cm = gauge_P(m, hat_gluon) + CM.gauge_phi(m) + CM.dterm(m) + CM.yukawa1(m) + CM.yukawa2(m)
        W = superpotential(m) if with_w else []
        quad += qm; cubic += cm + W; quad_m += qm
        quad_b += kinetic_P(m); cubic_b += gauge_P(m, hat_gluon)
        verts += [B.Vertex(f"Pg_{m}", gauge_P(m, hat_gluon), 1), B.Vertex(f"sg_{m}", CM.gauge_phi(m), 1),
                  B.Vertex(f"sea_{m}", zero(CM.seagull_phi(m)), 2), B.Vertex(f"Dt_{m}", CM.dterm(m), 1),
                  B.Vertex(f"Y1_{m}", CM.yukawa1(m), 1), B.Vertex(f"Y2_{m}", CM.yukawa2(m), 1)]
        if with_w:
            verts += [B.Vertex(f"W_{m}", W, 1)]
    R_susy = make_R_susy(susy4)
    ds = CM.delta(quad, cubic, R_susy, keep=keep_ds, quad_lin=quad_m)
    db = CM.delta(quad_b, cubic_b, R_brst, keep=keep_db, quad_lin=quad_b)
    D2 = [t for t in ds if len(t.slots) == 2]
    D3 = [t for t in ds if len(t.slots) == 3]
    return dict(verts=verts, MIX=MIX, quad=quad, cubic=cubic, quad_m=quad_m,
                DS2=B.Vertex("DeltaS2", zero(D2), 0), DS3=B.Vertex("DeltaS3", zero(D3), 1),
                DB=B.Vertex("DeltaB", zero(db), 1), DS_terms=ds, DB_terms=db, D2_terms=D2, D3_terms=D3,
                R_susy=R_susy)


# ------------------------------------------------------------------------------------------------ Delta_BRST basis
def brst_basis(m="P"):
    """B_S = c^C S_C Psibar gammahat gamma5 dhat Psi  and  B_A = (dhat c^C) Psibar gammahat A_C Psi  as engine Terms
    (t1_delta_brst.py: Delta_BRST = -g B_S - g/2 B_A without, -g B_S with the antisymmetric hat-gluon coupling)"""
    P = lambda c: SSlot("L", c, sp=m)
    BS = [term([SSlot("c", "y"), P("x"), P("z")], 0.5j * C4, hm=[(2, "m")], bil=[(1, 2, ["m"])],
               col=[("r", m, "y", "x", "z")], name="BS1"),
          term([SSlot("c", "y"), P("x"), P("z")], 0.5j * C4, hm=[(2, "m")], bil=[(1, 2, ["m"])],
               col=[("r", m, "y", "z", "x")], name="BS2")]
    BA = [term([SSlot("c", "y"), P("x"), P("z")], 1j * (C4 @ G5), hm=[(0, "m")], bil=[(1, 2, ["m"])],
               col=[("rA", m, "y", "x", "z")], name="BA")]
    return BS, BA


def scaled(ts, c):
    return [B.Term(t.slots, c * t.tensor, t.mom_slots, t.hat_mom, t.bilinears, t.colour, t.name, t.order) for t in ts]


def insertion_vertices(V, hat_gluon=False, m="P"):
    """the evanescent insertions as tagged vertices:
       DS[g]  : Delta_SUSY from gauge, Yukawa and kinetic terms (no superpotential tensor)
       DS[Wb] : Delta_SUSY carrying Wbar^{IJK} (the author's Delta_SUSY,2)
       DS[W]  : Delta_SUSY carrying y_{IJK}
       DB[S]  : -g B_S (the author's eq:bmhv-delta-brst)
       DB[A]  : -g/2 B_A (absent with the hat-gluon coupling)"""
    zero = lambda ts: [B.Term(t.slots, t.tensor, t.mom_slots, t.hat_mom, t.bilinears, t.colour, t.name, 0) for t in ts]
    grp = {"g": [], "Wb": [], "W": []}
    for t in V["D3_terms"]:
        heads = {c[0] for c in t.colour}
        grp["Wb" if "Yb" in heads else "W" if "Y" in heads else "g"].append(t)
    DS = [B.Vertex(f"DS[{k}]", zero(v), 1) for k, v in grp.items() if v]
    BS, BA = brst_basis(m)
    DB = [B.Vertex("DB[S]", scaled(BS, -g), 1)]
    if not hat_gluon:
        DB.append(B.Vertex("DB[A]", scaled(BA, -0.5 * g), 1))
    return DS, DB
