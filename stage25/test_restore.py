"""Check: one-loop BMHV breaking of the elementary Ward identity in the V-Lambda channel, from the evanescent Delta_0.
Restoration by the finite counterterm  a S_V + b S_lambda  needs  (a - b) Q(S_V)|_{V Lambda} = -LIM [Delta_0].Gamma."""
import numpy as np
import bmhv as B, model as MD

eng = B.Engine(n_ext=1, emax=2)
ring = B.Ring(MD.Model, eng)
gg, D0 = MD.gaugino_gluon(), MD.delta0()
res = ring.run(D0, [gg], [("V", [1], "C"), ("L", [-1], "D")])
QV = MD.QV_bar_spinor()          # [N, j] : i (Xi^T C gamma^N)_j
for ck, d in res.items():
    print("colour", ck)
    R0 = {ee: dd.get(0, 0) for ee, dd in d.items()}
    R1 = {ee: dd.get(1, 0) for ee, dd in d.items()}
    print("  pole (n^0) max:", max(np.abs(a).max() if np.ndim(a) else abs(a) for a in R0.values()))
    # structure S(p)_{mu j} = -(p^2 delta_{N mu} - p_N p_mu) QV[N, j]
    ratios = []
    for ee, a in R1.items():
        if np.abs(a).max() < 1e-12:
            continue
        e = np.array(ee)
        S = np.zeros((4, 4), dtype=complex)
        for mu in range(4):
            for N in range(4):
                # coefficient of the monomial p^ee in -(p^2 delta - p p)
                c = 0
                if sum(ee) == 2:
                    if mu == N and max(ee) == 2:
                        c += -1
                    if ee == tuple((1 if x in (N, mu) else 0) * (2 if N == mu and x == N else 1) for x in range(4)):
                        c += 1
                S[mu] += c * QV[N]
        fin = -2 * a                      # finite part (units 1/16pi^2)
        mask = np.abs(S) > 1e-12
        if mask.any():
            ratios.append(fin[mask] / S[mask])
        print("  ", ee, "finite (x 1/16pi^2):", np.round(fin, 6).tolist())
    r = np.concatenate(ratios)
    print("  LIM[Delta0].Gamma = X * (d_M F_MN)(i Xi C gamma_N Lambda) with X (units FF/16pi^2):", np.round(r, 6))
