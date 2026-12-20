#!/usr/bin/env python3
"""Stage 26 (chiral, final scheme): general renormalizable N=1 gauge theory in BMHV with sterile partners.

Gauge algebra g (structure constants F), one matter species P in an arbitrary, possibly reducible and complex,
representation rho (nabla = d + g V rho), superpotentials W = y_{IJK} phi^I phi^J phi^K / 6 and
Wbar = ybar^{IJK} phibar_I phibar_J phibar_K / 6.  All colour stays symbolic: F_{abc}, rho(a)_{IJ}, y_{IJK}, ybar^{IJK}.

The gamma_5 / Majorana choice (standard BMHV for chiral fermions):
  * every Weyl fermion psi^I in R gets a sterile partner chi_I in Rbar; in Majorana form Psi = (psi^I, psibar_I) and
    Z = (chi_I, chibar^I).  The kinetic term is the d-dimensional Dirac term of (psi, chibar):
        1/2 Psi Kbar Psi + 1/2 Z Kbar Z + 1/2 (Psi Khat Z + Z Khat Psi),
    so the hat part pairs psi^I with chi_I (an R x Rbar contraction): every colour contraction is covariant;
  * propagators: <Psi Psi> = <Z Z> = pslash_bar / p^2 and <Psi Z> = pslash_hat / p^2 (d-dimensional p^2);
  * the gauge coupling is purely four-dimensional, g psibar sigmabar^mu V_mu rho psi; Z is sterile (s Z = 0);
  * BRST is broken only by the hat kinetic term: Delta_BRST = s_d S_d is proportional to rho (covariant);
  * the matter SUSY transformations are those of cmodel (four-dimensional, chiral projectors); Delta_SUSY has quadratic
    and cubic parts.  The superpotential vertices are the Stage 26 adjoint ones with tr(t t t) -> the symmetric tensor.
"""
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "stage25"))
import bmhv as B
import model as MD
import mmodel as MM
import cmodel as CM
import cring as CR
import mring as MR
import fp as FP

C4, GAM, G5 = MD.C4, MD.GAM, MD.G5
SSlot, term = MM.SSlot, MM.term
g = CM.g


def zsp(m):
    return "Z" + m


def sterile(sp_):
    return sp_.startswith("Z")


def can_line(a, b):
    if a.f == "L" and b.f == "L":
        sa, sb = MM.species(a), MM.species(b)
        return sa == sb or sa == zsp(sb) or sb == zsp(sa)
    if a.f == "V" and b.f == "V":
        return a.hat == b.hat
    pair = {a.f, b.f}
    if pair in ({"S", "Sb"}, {"F", "Fb"}):
        return MM.species(a) == MM.species(b)
    return pair == {"c", "cb"} or (a.f == "D" and b.f == "D")


for mod in (B, MM, CM):
    mod.can_line = can_line


class SterileMixin:
    """<Psi Psi> and <Z Z>: barred branch only;  <Psi Z>: hat branch only;  gaugino: full d-dimensional"""

    def propagator(self, sa, sb, mom_first, ax_a, ax_b):
        br = super().propagator(sa, sb, mom_first, ax_a, ax_b)
        if sa.f != "L":
            return br
        s1, s2 = MM.species(sa), MM.species(sb)
        if s1 == "G":
            return br
        if s1 == s2:
            return [b for b in br if not b[1]]
        return [b for b in br if b[1]]


class SRing(SterileMixin, CR.ColourMixin, MR.MatterMixin, FP.FPRing):
    pass


# ------------------------------------------------------------------------------------------------ vertices
def kinetic_P(m):
    bar, hat = MM.kinetic_spinor(m)
    P = lambda c: SSlot("L", c, sp=m)
    Z = lambda c: SSlot("L", c, sp=zsp(m))
    mix = [term([P("x"), Z("y")], 0.5j * (C4 @ G5), hm=[(1, "m")], bil=[(0, 1, ["m"])], col=[("d", "x", "y")],
                name=f"kin_{m}Z_hat"),
           term([Z("x"), P("y")], 0.5j * (C4 @ G5), hm=[(1, "m")], bil=[(0, 1, ["m"])], col=[("d", "x", "y")],
                name=f"kin_Z{m}_hat")]
    return [bar] + mix


def gauge_P(m):
    return [CM.gauge_P(m)[0]]                      # barred, chiral (right block x, left block z)


def superpotential(m, y=True, yb=True):
    """W: 1/2 y_{xyz} (F phi phi) and 1/2 y_{xyz} (phi psi psi);  Wbar: 1/2 ybar (Fbar phibar phibar), 1/2 ybar (phibar
    psibar psibar) -- the Stage 26 adjoint vertices with ybar tr(t_x t_y t_z) -> 1/2 ybar^{xyz} (symmetric)"""
    EPS = MM.EPS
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


def R_susy(slot):
    if slot.f == "L" and sterile(MM.species(slot)):
        return []
    return CM.R_susy(slot)


def R_brst(slot):
    if slot.f == "L" and sterile(MM.species(slot)):
        return []
    return CM.R_brst(slot)


def build(species, with_w=True, *, threshold=1e-14):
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
        cm = gauge_P(m) + CM.gauge_phi(m) + CM.dterm(m) + CM.yukawa1(m) + CM.yukawa2(m)
        W = superpotential(m) if with_w else []
        quad += qm; cubic += cm + W; quad_m += qm
        quad_b += kinetic_P(m); cubic_b += gauge_P(m)
        verts += [B.Vertex(f"Pg_{m}", gauge_P(m), 1), B.Vertex(f"sg_{m}", CM.gauge_phi(m), 1),
                  B.Vertex(f"sea_{m}", zero(CM.seagull_phi(m)), 2), B.Vertex(f"Dt_{m}", CM.dterm(m), 1),
                  B.Vertex(f"Y1_{m}", CM.yukawa1(m), 1), B.Vertex(f"Y2_{m}", CM.yukawa2(m), 1)]
        if with_w:
            verts += [B.Vertex(f"W_{m}", W, 1)]
    ds = CM.delta(quad, cubic, R_susy, quad_lin=quad_m, threshold=threshold)
    db = CM.delta(quad_b, cubic_b, R_brst, keep=(3,), quad_lin=quad_b, threshold=threshold)
    D2 = [t for t in ds if len(t.slots) == 2]
    D3 = [t for t in ds if len(t.slots) == 3]
    return dict(verts=verts, MIX=MIX,
                DS2=B.Vertex("DeltaS2", zero(D2), 0), DS3=B.Vertex("DeltaS3", zero(D3), 1),
                DB=B.Vertex("DeltaB", zero(db), 1), DS_terms=ds, DB_terms=db)
