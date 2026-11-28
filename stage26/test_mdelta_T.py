"""Matter breaking, Taylor engine (general external momenta): poles of [Delta].Gamma^(1) must vanish."""
import numpy as np
import mring as MR, mvertices as MV, bmhv as B, model as MD
for name, ext, D in [("V L", [("V", [1], "C"), ("L", [-1], "D")], MV.DELTA_G),
                     ("Sb LP", [("Sb", [1], "C"), ("LP", [-1], "D")], MV.DELTA_G),
                     ("S LP", [("S", [1], "C"), ("LP", [-1], "D")], MV.DELTA_G),
                     ("F LP", [("F", [1], "C"), ("LP", [-1], "D")], MV.DELTA_G),
                     ("Fb LP", [("Fb", [1], "C"), ("LP", [-1], "D")], MV.DELTA_G),
                     ("D L", [("D", [1], "C"), ("L", [-1], "D")], MV.DELTA_G),
                     ("Sb L", [("Sb", [1], "C"), ("L", [-1], "D")], MV.DELTA_G),
                     ("Sb Sb LP? (yb) Sb LP", [("Sb", [1], "C"), ("LP", [-1], "D")], MV.DELTA_YB)]:
    eng = B.Engine(n_ext=1, emax=2)
    ring = MR.MRingT(MD.Model, eng)
    acc = {}
    pool = MV.ORD_G + ([MV.WB] if D is MV.DELTA_YB else [])
    for v in pool:
        if v.order != 1:
            continue
        res = ring.run(D, [v], ext, order=None)
        for key, d in res.items():
            for ee, dd in d.items():
                for npow, arr in dd.items():
                    acc[(key, ee, npow)] = acc.get((key, ee, npow), 0) + arr
    pole = max([np.abs(a).max() for (k, e, n), a in acc.items() if n == 0] + [0])
    fin = max([np.abs(a).max() for (k, e, n), a in acc.items() if n == 1] + [0])
    print(f"{name:22s} pole max {pole:.3g}   finite max {fin:.3g}", flush=True)
