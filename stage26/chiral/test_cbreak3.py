"""BRST breaking Delta_BRST in three-point channels (V V c) and (V c with a scalar loop?) — positive control."""
import sys
sys.path.insert(0, ".."); sys.path.insert(0, "../../stage25")
import numpy as np, itertools
import rep as RP, cmodel as CM, cring as CR, bmhv as B, model as MD

def run(name, ext, spaces, emax=1):
    mdl = RP.model(name)
    V = CM.build(list(mdl["reps"]))
    eng = B.Engine(n_ext=2, emax=emax)
    ring = CR.CRingT(MD.Model, eng)
    dims = [mdl["F"].shape[0] if s == "adj" else mdl["reps"][s].shape[1] for _, s in spaces]
    vecs = [np.random.default_rng(31 + i).normal(size=d) for i, d in enumerate(dims)]
    acc = {}
    pool = [v for v in V["verts"] if v.order == 1]
    for v1, v2 in itertools.product(pool, repeat=2):
        for key, d in ring.run(V["DB"], [v1, v2], ext, order=None).items():
            T = CR.colour_tensor(key, mdl, spaces)
            w = np.einsum("ijk,i,j,k->", T, *vecs)
            for ee, dd in d.items():
                for npow, arr in dd.items():
                    if npow <= 1:
                        acc[(ee, npow)] = acc.get((ee, npow), 0) + w * np.asarray(arr)
    out = {0: 0.0, 1: 0.0}
    for (ee, npow), a in acc.items():
        out[npow] = max(out[npow], float(np.abs(a).max()))
    return out

# positive control: one anomalous fundamental; and matter channel (c, psi, psi)
r = run("su3_3", [("V", [1, 0], "C"), ("V", [0, 1], "D"), ("c", [-1, -1], "E")], [("C", "adj"), ("D", "adj"), ("E", "adj")])
print("su3_3 (anomalous) Delta_BRST in V V c: pole %.3g  finite %.3g" % (r[0], r[1]), flush=True)
mdl = RP.model("su3_3")
import numpy as np
d = RP.anomaly(mdl["reps"]["P1"])
print("   anomaly tensor |d_abc| max", round(float(np.abs(d).max()), 4))
for name in ("su3_3_3b", "gl3_adj"):
    r = run(name, [("c", [1, 0], "C"), ("LP1", [0, 1], "D"), ("LP1", [-1, -1], "E")], [("C", "adj"), ("D", "P1"), ("E", "P1")])
    print(name, "Delta_BRST in c psi psi: pole %.3g  finite %.3g" % (r[0], r[1]), flush=True)
