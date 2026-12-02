#!/usr/bin/env python3
"""Ch3-2 (1): open-index pair frak f_A frak f_B at order g^3, channel (lambdabar, V, V), diagram by diagram.

Split by colour into ONE-SITE graphs (the ring closes on one letter; colour delta_{A.} or a 2-cycle on A or B) and
TWO-SITE graphs (colour chain A - X - Z - Y - B through the three outputs).  Checks:
 (a) one-site total = -1/4 [ s_1(fhat_A) fhat_B + fhat_A s_1(fhat_B) ]_{g^3}  with the article's eq:bmhv-s1-fhat
     s_1(fhat_B) = -(g^2C_2/8pi^2) E_B + (g^3 C_2/32pi^2) C_{BDE} V^E_{+a} lambdabar^{aD}   (c = 0, Phi^dd = 0);
 (b) two-site total = covariant completion (nabla, f with f_nl, E covariant) of the order-g^2 two-site result
     -1/2 (c4+c5) T1 - 2/3 (c4+c5) T2 + 1/12 (c4+c5) T3   (engine units)  + extra structures, fitted;
 (c) per-family table (boxes, quartic triangles, curvature triangles, hat-gluon triangles, bubbles) on the
     six chain-colour structures.
-> out/open3_fit.json"""
import json, sys, warnings
import numpy as np, sympy as sp
import lib36 as L, ops36 as O
import ana_open as AO
import ana_glue as G
warnings.filterwarnings("ignore")
d = json.load(open(L.OUT / "ff_offshell.json"))
ext3 = AO.ext3
FREE = ["A", "B", "C", "D", "E"]
SYMS = L.syms_for(ext3)


def is_one_site(ck):
    Fs, ds = ck
    for p in ds:
        if "A" in p or "B" in p:
            return True
    for a in ("A", "B"):
        fa = [f for f in Fs if a in f]
        for f in fa:
            dums = set(f) - {a}
            for g2 in Fs:
                if g2 is not f and dums <= set(g2):
                    return True
    return False


def split_total(filter_fn=None):
    one, two, fam1, fam2 = {}, {}, {}, {}
    for lab, ent in d["g3_LVV"].items():
        cd = L.to_cdict(ent)
        f = G.family(lab)
        for ck, e in cd.items():
            if is_one_site(ck):
                one = L.add_cdict(one, {ck: e}); fam1[f] = L.add_cdict(fam1.get(f, {}), {ck: e})
            else:
                two = L.add_cdict(two, {ck: e}); fam2[f] = L.add_cdict(fam2.get(f, {}), {ck: e})
    return one, two, fam1, fam2


def chain(p, q, m):
    """F_{A p u} F_{B q v} F_{m u v}"""
    u, v = O.fresh(), O.fresh()
    return [("F", "A", p, u), ("F", "B", q, v), ("F", m, u, v)]


def lin_comb(pairs):
    def f(_lab=None):
        out = []
        for c, op in pairs:
            out += [(c * k, cc, fs) for (k, cc, fs) in op()]
        return out
    return f


def main():
    one, two, fam1, fam2 = split_total()
    res = {}
    cols = O.COL2()
    c = dict(cols)
    T1 = lambda col: O.eps_pair(lambda a: O.nabla(O.fN(), "+", a), lambda b: O.lbN(b), col)
    T2 = lambda col: O.pair(O.fN(), O.Elam(), col)
    T3 = lambda col: O.eps_pair(lambda a: O.Vp(a), lambda b: O.nabla(O.Elam(), "+", b), col)
    W = lambda col: O.pair(AO.Vlb(), O.fN(), col)
    # (a) one-site prediction
    pred1 = lin_comb([(-3, T2(c["dAx dBy"])), (-3, T2(c["dAy dBx"])), (-0.75, W(c["dAx dBy"])), (-0.75, W(c["dAy dBx"]))])
    me1 = O.me(pred1, ext3)
    r, mx, nr, ny = L.fit(L.add_cdict(one, me1, -1), [], FREE, SYMS, nsample=600)
    res["one_site_minus_prediction_norm"] = ny
    r, mx, nr, ny1 = L.fit(one, [me1], FREE, SYMS, nsample=600)
    res["one_site_fit_to_prediction"] = dict(ratio=str(L.qround(r[0])), resid=mx, norm=ny1)
    print("one-site:", res["one_site_minus_prediction_norm"], res["one_site_fit_to_prediction"], flush=True)
    # (b) two-site: covariant completion of the g^2 two-site result
    cov = lin_comb([(-0.5, T1(c["F_Axu F_uBy"])), (-0.5, T1(c["F_Ayu F_uBx"])),
                    (-2 / 3, T2(c["F_Axu F_uBy"])), (-2 / 3, T2(c["F_Ayu F_uBx"])),
                    (1 / 12, T3(c["F_Axu F_uBy"])), (1 / 12, T3(c["F_Ayu F_uBx"]))])
    mecov = O.me(cov, ext3)
    diff = L.add_cdict(two, mecov, -1)
    res["two_site_norm"] = L.fit(two, [], FREE, SYMS, nsample=600)[3]
    res["two_site_minus_cov_completion_norm"] = L.fit(diff, [], FREE, SYMS, nsample=600)[3]
    print("two-site norms:", res["two_site_norm"], res["two_site_minus_cov_completion_norm"], flush=True)
    # extra structures: T4-type [V,V].E and W-type [V,lambdabar].f, and Q(V V dV)-type, all with chain colours
    extras = []
    for (p, q, m) in [("x", "y", "z")]:
        pass
    def T4chain(perm):
        def f(_lab=None):
            out = []
            for (a, b), e in O.EPS.items():
                x, y, z = O.fresh(), O.fresh(), O.fresh()
                lab = dict(zip("xyz", (x, y, z)))
                colour = chain(lab[perm[0]], lab[perm[1]], lab[perm[2]])
                for (k1, c1, f1) in O.Vp(a)(x):
                    for (k2, c2, f2) in O.Vp(b)(y):
                        for (k3, c3, f3) in O.Elam()(z):
                            out.append((e * k1 * k2 * k3, colour + c1 + c2 + c3, f1 + f2 + f3))
            return out
        return f
    def Wchain(perm):
        def f(_lab=None):
            out = []
            for (a, b), e in O.EPS.items():
                x, y, z = O.fresh(), O.fresh(), O.fresh()
                lab = dict(zip("xyz", (x, y, z)))
                colour = chain(lab[perm[0]], lab[perm[1]], lab[perm[2]])
                for (k1, c1, f1) in O.Vp(a)(x):
                    for (k2, c2, f2) in O.lbN(b)(y):
                        for (k3, c3, f3) in O.fN()(z):
                            out.append((e * k1 * k2 * k3, colour + c1 + c2 + c3, f1 + f2 + f3))
            return out
        return f
    perms = ["xyz", "xzy", "yxz", "yzx", "zxy", "zyx"]
    basis = [("T4ch[" + pm + "]", O.me(T4chain(pm), ext3)) for pm in perms] + \
            [("Wch[" + pm + "]", O.me(Wchain(pm), ext3)) for pm in perms]
    r, mx, nr, ny = L.fit(diff, [b for _, b in basis], FREE, SYMS, nsample=600)
    res["two_site_extra_fit"] = dict(coeffs={n: str(L.qround(x)) for (n, _), x in zip(basis, r) if abs(x) > 1e-9},
                                     resid=mx, resid_norm=nr, norm=ny)
    print("two-site extra fit:", res["two_site_extra_fit"], flush=True)
    json.dump(res, open(L.OUT / "open3_fit.json", "w"), indent=1)


if __name__ == "__main__":
    main()
