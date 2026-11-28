"""Calibrate the symbolic Delta = s_d S builder on pure SYM against Stage 25's Delta_0 (V-Lambda channel, X = 2/3),
and check the lambda^3 channel."""
import sys
import numpy as np
import mmodel as MM
import bmhv as B, model as MD

def vertex(terms, name):
    return B.Vertex(name, [MM.retag(t) if not isinstance(t.slots[0], MM.SSlot) else t for t in terms], 1)

gg = vertex(MD.gaugino_gluon().terms, "gg")
quad = MM.kinetic_spinor("G") + MM.DD()
cubic = [MM.retag(t) for t in MD.gaugino_gluon().terms + MD.three_gluon().terms]
QV = MD.QV_bar_spinor()

def X_of(Dv):
    eng = B.Engine(n_ext=1, emax=2)
    ring = B.Ring(MD.Model, eng)
    r = ring.run(Dv, [gg], [("V", [1], "C"), ("L", [-1], "D")])
    out = {}
    for ck, d in r.items():
        fin = -2 * d.get((0, 2, 0, 0), {}).get(1, np.zeros((4, 4)))
        S = np.zeros((4, 4), dtype=complex)
        for mu in range(4):
            if mu != 1:
                S[mu] = -QV[mu]
        mask = np.abs(S) > 1e-12
        pole = max(np.abs(v[0]).max() for v in d.values() if 0 in v) if any(0 in v for v in d.values()) else 0
        out[str(ck)] = (np.round((fin[mask] / S[mask]), 8), pole)
    return out

print("Stage 25 Delta_0:", X_of(MD.delta0()))
for conv in ("left", "right"):
    D = MM.delta(quad, cubic, conv)
    print(conv, "terms:", len(D))
    print("   ", X_of(B.Vertex("Delta", D, 1)))
