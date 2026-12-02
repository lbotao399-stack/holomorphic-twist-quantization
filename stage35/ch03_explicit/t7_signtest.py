"""Sign convention of the ring for operator insertions: insert the gaugino kinetic density
O = 1/2 Lambda^T C_d gamma^M d_M Lambda (bar + hat) at zero momentum into <Lambda Lambda>.  Since O = d S/d zeta for
S = zeta * kinetic + ..., the insertion equals d/dzeta of the two-point vertex function: K - Sigma.  The ring should
therefore return -1 times the gaugino self-energy pole (pole/tree = +1 from the Stage 25 check)."""
import numpy as np
import pdiag as P
B, MD = P.B, P.MD
C4, GAM, G5 = MD.C4, MD.GAM, MD.G5
T = np.zeros((4, 4, 4), dtype=complex)          # [i, j, mu]: 1/2 (C gamma^mu)_ij * (i p_mu of slot 1)
for mu in range(4):
    T[:, :, mu] = 0.5 * (C4 @ GAM[mu]) * 1j
bar = B.Term([B.Slot("L", "x"), B.Slot("L", "y")], T, mom_slots=[1], bilinears=[(0, 1, [])], colour=[("d", "x", "y")], name="K_bar")
hat = B.Term([B.Slot("L", "x"), B.Slot("L", "y")], 0.5 * (C4 @ G5) * 1j, hat_mom=[(1, "m")], bilinears=[(0, 1, ["m"])],
             colour=[("d", "x", "y")], name="K_hat")
X = B.Vertex("K", [bar, hat], 0)
gg = MD.gaugino_gluon()
eng = B.Engine(n_ext=1, emax=2)
ring = B.Ring(MD.Model, eng)
res = ring.run(X, [gg, gg], [("L", [1], "C"), ("L", [-1], "D")])
tree = None
for ck, d in res.items():
    for ee, dd in sorted(d.items()):
        a = dd.get(0, 0)
        if np.abs(np.asarray(a)).max() > 1e-12:
            print("insertion pole", ck, ee, np.round(np.asarray(a), 6).tolist())
# self-energy pole for comparison (as in Stage 25 test_selfenergy): ring gg,[gg] divided by 2
res2 = ring.run(gg, [gg], [("L", [1], "C"), ("L", [-1], "D")])
for ck, d in res2.items():
    for ee, dd in sorted(d.items()):
        a = dd.get(0, 0)
        if np.abs(np.asarray(a)).max() > 1e-12:
            print("self-energy pole/2", ck, ee, np.round(np.asarray(a) / 2, 6).tolist())
