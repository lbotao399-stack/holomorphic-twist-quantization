"""Ghost self-energy pole (Feynman gauge): expected Gamma^(1)/Gamma^(0) = -(Z_c - 1) = -1/2 in the units where the
gaugino ratio is +1 (Z_lambda = 1 - eps_hat)."""
import numpy as np
import bmhv as B, model as MD
eng = B.Engine(n_ext=1, emax=2)
ring = B.Ring(MD.Model, eng)
gh = MD.ghost_gluon()
res = ring.run(gh, [gh], [("cb", [1], "C"), ("c", [-1], "D")])
for ck, d in res.items():
    for ee, dd in sorted(d.items()):
        a = dd.get(0, 0) / 2
        if np.abs(a).max() > 1e-12:
            print(ck, ee, np.round(a, 6))
# tree: S = sum_p cbar(-p)(-p^2)c(p) -> coefficient of cbar(p) c(-p) is -p^2 ; ratio = loop / tree
