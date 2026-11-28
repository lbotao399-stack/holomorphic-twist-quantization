"""Stage 26: vertex sets and breaking insertions of N=1 SYM + adjoint chiral multiplet (Feynman gauge, BMHV)."""
import bmhv as B
import model as MD
import mmodel as MM

GG = B.Vertex("gg", [MM.retag(t) for t in MD.gaugino_gluon().terms], 1)
G3 = B.Vertex("3g", [MM.retag(t) for t in MD.three_gluon().terms], 1)
GH = B.Vertex("gh", [MM.retag(t) for t in MD.ghost_gluon().terms], 1)
PG = B.Vertex("Pg", MM.fermion_gluon("P"), 1)
SG = B.Vertex("sg", MM.scalar_gluon(), 1)
SEA = B.Vertex("sea", [B.Term(t.slots, t.tensor, t.mom_slots, t.hat_mom, t.bilinears, t.colour, t.name, 0)
                       for t in MM.scalar_seagull()], 2)
DT = B.Vertex("Dterm", MM.d_term(), 1)
Y1 = B.Vertex("Y1", MM.yukawa1(), 1)
Y2 = B.Vertex("Y2", MM.yukawa2(), 1)
WB = B.Vertex("Wbar", MM.superpotential(y=0.0, yb=1.0), 1)
MIX = B.Vertex("mix", [MM.retag(t) for t in MD.mixing().terms], 0)

QUAD = MM.kinetic_spinor("G") + MM.kinetic_spinor("P") + MM.DD() + MM.FbF()
CUBIC_G = GG.terms + G3.terms + PG.terms + SG.terms + DT.terms + Y1.terms + Y2.terms


def _zero_order(terms):
    return [B.Term(t.slots, t.tensor, t.mom_slots, t.hat_mom, t.bilinears, t.colour, t.name, 0) for t in terms]


DELTA_G = B.Vertex("Delta_g", _zero_order(MM.delta(QUAD, CUBIC_G)), 1)
DELTA_YB = B.Vertex("Delta_yb", _zero_order(MM.delta([], WB.terms)), 1)
ORD_G = [GG, G3, GH, PG, SG, SEA, DT, Y1, Y2]
