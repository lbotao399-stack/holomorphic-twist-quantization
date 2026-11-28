"""Chiral BMHV breakings in elementary channels (Taylor engine, general momenta): poles must vanish; BRST breaking
vanishes for real representations.  Colour contracted numerically with random external vectors."""
import sys
sys.path.insert(0, ".."); sys.path.insert(0, "../../stage25")
import numpy as np
import rep as RP, cmodel as CM, cring as CR, bmhv as B, model as MD

rng = np.random.default_rng(7)
def weight(ck, mdl, spaces):
    T = CR.colour_tensor(ck, mdl, spaces)
    for ax in range(T.ndim):
        v = rng.normal(size=T.shape[0]) if False else None
    return T

def run(name, D, ext, spaces, pool):
    mdl = RP.model(name)
    eng = B.Engine(n_ext=1, emax=2)
    ring = CR.CRingT(MD.Model, eng)
    acc = {}
    vecs = [np.random.default_rng(11 + i).normal(size=(RP.model(name)["F"].shape[0] if s == "adj" else mdl["reps"][s].shape[1]))
            for i, (_, s) in enumerate(spaces)]
    for v in pool:
        if v.order != 1:
            continue
        for key, d in ring.run(D, [v], ext, order=None).items():
            ck = key
            T = CR.colour_tensor(ck, mdl, spaces)
            w = np.einsum("ij,i,j->", T, vecs[0], vecs[1])
            for ee, dd in d.items():
                for npow, arr in dd.items():
                    if npow > 1:
                        continue
                    acc[(ee, npow)] = acc.get((ee, npow), 0) + w * np.asarray(arr)
    out = {0: 0.0, 1: 0.0}
    for (ee, npow), a in acc.items():
        out[npow] = max(out[npow], float(np.abs(a).max()))
    return out

for name in ("gl3_adj", "su3_3_3b"):
    mdl = RP.model(name)
    sp = list(mdl["reps"])
    V = CM.build(sp)
    m = sp[0]
    chans = [("V c", [("V", [1], "C"), ("c", [-1], "D")], [("C", "adj"), ("D", "adj")], "DB"),
             ("V V", [("V", [1], "C"), ("V", [-1], "D")], [("C", "adj"), ("D", "adj")], "DB"),
             ("V L", [("V", [1], "C"), ("L", [-1], "D")], [("C", "adj"), ("D", "adj")], "DS"),
             ("Sb LP", [("Sb" + m, [1], "C"), ("L" + m, [-1], "D")], [("C", m), ("D", m)], "DS"),
             ("S LP", [("S" + m, [1], "C"), ("L" + m, [-1], "D")], [("C", m), ("D", m)], "DS"),
             ("F LP", [("F" + m, [1], "C"), ("L" + m, [-1], "D")], [("C", m), ("D", m)], "DS")]
    for cname, ext, spaces, which in chans:
        Ds = [V["DB"]] if which == "DB" else [V["DS3"]]
        acc = run(name, Ds[0], ext, spaces, V["verts"])
        print(f"{name:9s} {which} {cname:7s} pole {acc[0]:.3g}   finite {acc[1]:.3g}", flush=True)
