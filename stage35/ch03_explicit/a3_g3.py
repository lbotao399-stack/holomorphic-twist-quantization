"""Analysis of out/g3_f1.json and out/g3_cf.json: per-diagram order-g^3 values relative to the order-g term of the
covariant completion of the order-g^2 result (engine convention: d_{+a} -> i h_a, nabla = d + g[V,.], g = 1).
Covariantization of the lambdabar momentum: b_a (multiplying lambdabar^C) -> -i F_{X D C} V_{+a}^D lambdabar^C."""
import json, sys
import numpy as np, sympy as sp
import pdiag as P
AN = P.AN
b1, b2 = AN.bp; lb1, lb2 = AN.lb0; V1, V2 = AN.V1
def parse(ent):
    fp = {}
    for ck, e in ent.items():
        c = json.loads(ck); c = (tuple(tuple(x) for x in c[0]), tuple(tuple(x) for x in c[1]))
        fp[c] = sp.sympify(e)
    return fp
def group(chan):
    out = {}
    for lab, ent in chan.items():
        k = P.canon(lab)
        for ck, e in parse(ent).items():
            out.setdefault(k, {})
            out[k][ck] = sp.expand(out[k].get(ck, 0) + e)
    return out
def two_site(fp, delta_pair):
    return {ck: e for ck, e in fp.items() if delta_pair not in ck[1]}
def one_site(fp, delta_pair):
    return {ck: e for ck, e in fp.items() if delta_pair in ck[1]}

def covariantize_b(fp2, newfree_map):
    """fp2: {ck: expr in b, lbA (and others)}; replace the factor linear in b (b_a lb_c eps-contracted) by
    -i F_{X D C} V_{+a}^D lb^C: returns {ck3: expr} with colour X contracted.  Implemented on the colour key by
    renaming the lambdabar colour C -> X and appending F(X, D, C)."""
    out = {}
    for ck, e in fp2.items():
        e = sp.expand(e)
        eb = sp.expand(e.subs({b1: 0, b2: 0}))
        lin = sp.expand(e - eb)
        # linear in b: coefficients
        cb1 = sp.diff(lin, b1); cb2 = sp.diff(lin, b2)
        assert sp.expand(lin - cb1 * b1 - cb2 * b2) == 0
        new = sp.expand(-sp.I * (cb1 * V1 + cb2 * V2))
        Fs, ds = ck
        ren = lambda x: "X" if x == "C" else x
        Fs2 = tuple(tuple(ren(y) for y in f) for f in Fs) + (("X", "D", "C"),)
        ds2 = tuple(tuple(ren(y) for y in d) for d in ds)
        if new != 0:
            out[(Fs2, ds2)] = sp.expand(out.get((Fs2, ds2), 0) + new)
    return out

if __name__ == "__main__":
    which = sys.argv[1]
    d = json.load(open(P.HERE / "out" / f"g3_{which}.json"))
    if which == "f1":
        g2 = group(d["g2_L"]); g3 = group(d["g3_LV"])
        # order-g^2 single-letter result (sum)
        tot2 = {}
        for k, fp in g2.items():
            for ck, e in fp.items():
                tot2[ck] = sp.expand(tot2.get(ck, 0) + e)
        print("g2 total:", {str(k): sp.factor(v) for k, v in tot2.items()})
        exp3 = covariantize_b(tot2, None)
        Texp = P.to_tensor(exp3, ["B", "C", "D"])
        tot = {}
        for k, fp in g3.items():
            T = P.to_tensor(fp, ["B", "C", "D"])
            r, res = P.ratio(T, Texp)
            print("g3 diagram", k, "ratio to covariant g3 term:", np.round(r, 6), "resid %.1e" % res)
            for m, v in T.items(): tot[m] = tot.get(m, 0) + v
        r, res = P.ratio(tot, Texp)
        print("g3 TOTAL ratio:", np.round(r, 8), "resid %.1e" % res)
    if which == "cf":
        g2 = {}
        for ch in ["g2_Lc", "g2_Lc_D0"]:
            for k, fp in group(d[ch]).items():
                g2[(ch,) + k] = fp
        tot2 = {}
        for k, fp in g2.items():
            for ck, e in two_site(fp, ("A", "D")).items():
                tot2[ck] = sp.expand(tot2.get(ck, 0) + e)
            print("g2", k, {str(c): sp.factor(e) for c, e in fp.items()})
        print("g2 two-site total:", {str(k): sp.factor(v) for k, v in tot2.items()})
        # rename ghost colour D -> E for the g^3 channel (L C, V D, c E)
        tot2E = {}
        for ck, e in tot2.items():
            ren = lambda x: "E" if x == "D" else x
            ck2 = (tuple(tuple(ren(y) for y in f) for f in ck[0]), tuple(tuple(ren(y) for y in dd) for dd in ck[1]))
            tot2E[ck2] = e
        exp3 = covariantize_b(tot2E, None)
        Texp = P.to_tensor(exp3, ["A", "B", "C", "D", "E"])
        tot = {}
        for ch in ["g3_LVc", "g3_LVc_D0"]:
            for k, fp in group(d[ch]).items():
                fp2 = two_site(fp, ("A", "E"))
                if not fp2: continue
                T = P.to_tensor(fp2, ["A", "B", "C", "D", "E"])
                r, res = P.ratio(T, Texp)
                print(ch, k, "ratio:", np.round(r, 6), "resid %.1e" % res, " norm %.2e" % max(np.abs(v).max() for v in T.values()))
                for m, v in T.items(): tot[m] = tot.get(m, 0) + v
        r, res = P.ratio(tot, Texp)
        print("g3 two-site TOTAL ratio:", np.round(r, 8), "resid %.1e" % res)
