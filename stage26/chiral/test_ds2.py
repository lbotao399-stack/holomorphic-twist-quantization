"""Quadratic SUSY breaking Delta_2 inserted with two cubic vertices: one-loop elementary channels, poles must vanish."""
import sys, itertools
sys.path.insert(0, ".."); sys.path.insert(0, "../../stage25")
import numpy as np
import rep as RP, cmodel as CM, cring as CR, bmhv as B, model as MD
for name in ("gl3_adj", "su3_3_3b"):
    mdl = RP.model(name); V = CM.build(list(mdl["reps"])); m = list(mdl["reps"])[0]
    for cname, ext, spaces in [("Sb LP", [("Sb" + m, [1], "C"), ("L" + m, [-1], "D")], [("C", m), ("D", m)]),
                               ("V L", [("V", [1], "C"), ("L", [-1], "D")], [("C", "adj"), ("D", "adj")]),
                               ("S LP", [("S" + m, [1], "C"), ("L" + m, [-1], "D")], [("C", m), ("D", m)])]:
        eng = B.Engine(n_ext=1, emax=2); ring = CR.CRingT(MD.Model, eng)
        dims = [mdl["F"].shape[0] if s == "adj" else mdl["reps"][s].shape[1] for _, s in spaces]
        vecs = [np.random.default_rng(5 + i).normal(size=d) for i, d in enumerate(dims)]
        acc = {}
        pool = [v for v in V["verts"] if v.order == 1]
        for v1, v2 in itertools.product(pool, repeat=2):
            for key, d in ring.run(V["DS2"], [v1, v2], ext, order=None).items():
                w = np.einsum("ij,i,j->", CR.colour_tensor(key, mdl, spaces), *vecs)
                for ee, dd in d.items():
                    for npow, arr in dd.items():
                        if npow <= 1:
                            acc[(ee, npow)] = acc.get((ee, npow), 0) + w * np.asarray(arr)
        pole = max([float(np.abs(a).max()) for (e, n), a in acc.items() if n == 0] + [0])
        fin = max([float(np.abs(a).max()) for (e, n), a in acc.items() if n == 1] + [0])
        print(f"{name:9s} Delta_2 {cname:6s} pole {pole:.3g}  finite {fin:.3g}", flush=True)
