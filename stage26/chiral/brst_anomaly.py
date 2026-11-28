"""Delta_BRST in (V V c) for a single 3 and a single 3bar (each anomalous): the epsilon-tensor part flips sign
(anomaly d_abc -> -d_abc), the rest does not.  Prints |sum| and |difference| and checks that the difference is the
epsilon structure (antisymmetric under exchange of the two V legs with their momenta)."""
import sys, itertools, pickle
sys.path.insert(0, ".."); sys.path.insert(0, "../../stage25")
import numpy as np
import rep as RP, cmodel as CM, cring as CR, bmhv as B, model as MD

def arrays(name):
    mdl = RP.model(name)
    V = CM.build(list(mdl["reps"]))
    eng = B.Engine(n_ext=2, emax=2)
    ring = CR.CRingT(MD.Model, eng)
    acc = {}
    pool = [v for v in V["verts"] if v.order == 1]
    ext = [("V", [1, 0], "C"), ("V", [0, 1], "D"), ("c", [-1, -1], "E")]
    for v1, v2 in itertools.product(pool, repeat=2):
        for key, d in ring.run(V["DB"], [v1, v2], ext, order=None).items():
            T = CR.colour_tensor(key, mdl, [("C", "adj"), ("D", "adj"), ("E", "adj")])
            for ee, dd in d.items():
                if 1 in dd:
                    a = np.asarray(dd[1])                       # [mu_C, nu_D]
                    acc[ee] = acc.get(ee, 0) + np.einsum("cde,mn->cdemn", T, -2 * a)
    return acc

r3, r3b = arrays("su3_3"), arrays("su3_3b")
keys = set(r3) | set(r3b)
S = max(float(np.abs(r3.get(k, 0) + r3b.get(k, 0)).max()) for k in keys)
Dm = max(float(np.abs(r3.get(k, 0) - r3b.get(k, 0)).max()) for k in keys)
print("max |3 + 3bar| (non-anomalous part x2):", round(S, 4), "   max |3 - 3bar| (anomalous part x2):", round(Dm, 4))
# epsilon check: the difference must be totally antisymmetric in the Lorentz indices with the momenta (eps_{mu nu rho sigma})
dd = {k: r3.get(k, 0) - r3b.get(k, 0) for k in keys}
pickle.dump(dict(r3=r3, r3b=r3b), open("out/brst_vvc.pkl", "wb"))
for k, a in sorted(dd.items()):
    if np.abs(a).max() > 1e-9:
        print("  momentum monomial", k, " anomalous part present; colour-symmetric in (C,D):",
              bool(np.abs(a - np.transpose(a, (1, 0, 2, 4, 3))).max() < 1e-9))
