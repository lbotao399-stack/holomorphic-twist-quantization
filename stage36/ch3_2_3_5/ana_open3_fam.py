#!/usr/bin/env python3
"""Ch3-2 (1): per-family decomposition of the open-index g^3 two-site graphs on an 18-element basis
  {T1,T2,T3} x {c4, c5} (covariant structures, free coefficients) + T4ch[6 chains] + Wch[6 chains],
and of the one-site graphs on {T2, W} x {c1, c2}.  -> out/open3_families.json"""
import json, warnings
import numpy as np
import lib36 as L, ops36 as O
import ana_open as AO, ana_open3 as A3
warnings.filterwarnings("ignore")
ext3 = AO.ext3; FREE = A3.FREE; SYMS = A3.SYMS
c = dict(O.COL2())
T1 = lambda col: O.eps_pair(lambda a: O.nabla(O.fN(), "+", a), lambda b: O.lbN(b), col)
T2 = lambda col: O.pair(O.fN(), O.Elam(), col)
T3 = lambda col: O.eps_pair(lambda a: O.Vp(a), lambda b: O.nabla(O.Elam(), "+", b), col)
W = lambda col: O.pair(AO.Vlb(), O.fN(), col)

def chain_op(kind, perm):
    def f(_lab=None):
        out = []
        for (a, b), e in O.EPS.items():
            x, y, z = O.fresh(), O.fresh(), O.fresh()
            lab = dict(zip("xyz", (x, y, z)))
            colour = A3.chain(lab[perm[0]], lab[perm[1]], lab[perm[2]])
            F2 = O.Vp(b) if kind == "T4" else O.lbN(b)
            F3 = O.Elam() if kind == "T4" else O.fN()
            for (k1, c1, f1) in O.Vp(a)(x):
                for (k2, c2, f2) in F2(y):
                    for (k3, c3, f3) in F3(z):
                        out.append((e * k1 * k2 * k3, colour + c1 + c2 + c3, f1 + f2 + f3))
        return out
    return f

perms = ["xyz", "xzy", "yxz", "yzx", "zxy", "zyx"]


def bases():
    B2 = [(f"T{i}[{cn}]", O.me(T(c[cn]), ext3)) for i, T in [(1, T1), (2, T2), (3, T3)] for cn in ["F_Axu F_uBy", "F_Ayu F_uBx"]]
    B2 += [(f"T4ch[{p}]", O.me(chain_op("T4", p), ext3)) for p in perms]
    B2 += [(f"Wch[{p}]", O.me(chain_op("W", p), ext3)) for p in perms]
    B1 = [(f"T2[{cn}]", O.me(T2(c[cn]), ext3)) for cn in ["dAx dBy", "dAy dBx"]] + \
         [(f"W[{cn}]", O.me(W(c[cn]), ext3)) for cn in ["dAx dBy", "dAy dBx"]]
    return B2, B1


if __name__ == "__main__":
    B2, B1 = bases()
    one, two, fam1, fam2 = A3.split_total()
    out = {"two_site": {}, "one_site": {}}
    for name, fams, basis in [("two_site", fam2, B2), ("one_site", fam1, B1)]:
        tot = {}
        for f, cd in sorted(fams.items()):
            r, mx, nr, ny = L.fit(cd, [b for _, b in basis], FREE, SYMS, nsample=600)
            out[name][f] = dict(coeffs={n: str(L.qround(x)) for (n, _), x in zip(basis, r) if abs(x) > 1e-9},
                                resid=mx, norm=ny)
            print(name, f, out[name][f], flush=True)
        tcd = two if name == "two_site" else one
        r, mx, nr, ny = L.fit(tcd, [b for _, b in basis], FREE, SYMS, nsample=600)
        out[name]["TOTAL"] = dict(coeffs={n: str(L.qround(x)) for (n, _), x in zip(basis, r) if abs(x) > 1e-9}, resid=mx, norm=ny)
        print(name, "TOTAL", out[name]["TOTAL"], flush=True)
    json.dump(out, open(L.OUT / "open3_families.json", "w"), indent=1)
