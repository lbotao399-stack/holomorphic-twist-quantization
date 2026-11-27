"""Delta_0 breaking in the lambda^3 channel (must vanish after LIM: the restoring counterterm cannot contribute there)."""
import numpy as np, time
import bmhv as B, model as MD
eng = B.Engine(n_ext=3, emax=0)
ring = B.Ring(MD.Model, eng)
gg, D0 = MD.gaugino_gluon(), MD.delta0()
t = time.time()
res = ring.run(D0, [gg, gg], [("L", [1, 0, 0], "C"), ("L", [0, 1, 0], "D"), ("L", [-1, -1, 0], "E")])
print("time %.1f" % (time.time() - t))
tot = 0
for ck, d in res.items():
    for ee, dd in d.items():
        for npow, a in dd.items():
            m = np.abs(a).max()
            print(ck, ee, "n^%d" % npow, "max |coef| =", round(float(m), 8))
