"""Engine checks: one-loop poles of the gaugino and gluon two-point functions (Feynman gauge, pure SYM)."""
import numpy as np, itertools, time
import bmhv as B, model as MD

eng = B.Engine(n_ext=1, emax=2)
ring = B.Ring(MD.Model, eng)
gg, g3, gh = MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon()

def show(res, label):
    for ck, d in res.items():
        for ee, dd in sorted(d.items()):
            for npow, arr in dd.items():
                if np.abs(arr).max() > 1e-12:
                    print(label, ck, ee, "n^%d" % npow, np.round(arr, 6).tolist())

t = time.time()
# gaugino: externals Lambda^C(p), Lambda^D(-p); ring of two gg vertices (divide by 2: X is an ordinary vertex)
res = ring.run(gg, [gg], [("L", [1], "C"), ("L", [-1], "D")])
print("time", time.time() - t)
for ck, d in res.items():
    for ee, dd in d.items():
        for npow in dd:
            dd[npow] = dd[npow] / 2
show(res, "LL")

# gluon: rings gg-gg, 3g-3g, gh-gh, gg-... ; X ordinary -> divide by 2
tot = {}
for X, seq, lab in [(gg, [gg], "gaugino"), (g3, [g3], "gluon"), (gh, [gh], "ghost")]:
    res = ring.run(X, seq, [("V", [1], "C"), ("V", [-1], "D")])
    for ck, d in res.items():
        for ee, dd in d.items():
            a = dd.get(0, 0) / 2
            if np.abs(a).max() > 1e-12:
                print(lab, ck, ee, np.round(a, 6).real.tolist() if np.abs(a.imag).max() < 1e-12 else np.round(a, 6).tolist())
            tot.setdefault(ck, {}).setdefault(ee, 0)
            tot[ck][ee] = tot[ck][ee] + a
print("total:")
for ck, d in tot.items():
    for ee, a in sorted(d.items()):
        if np.abs(a).max() > 1e-12:
            print(ck, ee, np.round(a, 6).real.tolist())
