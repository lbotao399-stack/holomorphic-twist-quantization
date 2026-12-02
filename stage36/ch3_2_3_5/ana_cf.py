#!/usr/bin/env python3
"""Ch3-2 flags on c^A fhat_B (Table 3.1 panel (b2)).  Engine operator c^A frak f_B = (i/2) c^A fhat_B.
 g^2 (lambdabar, c): two-site part fitted on  P1 = F_{A e u}F_{B d u} E^d c^e  and  P2 = F_{A e u}F_{B d u} lambdabar^{a d} d_{+a} c^e
   (the article's C_{AEG} kappa^{GH} C_{BDH} [ (nabla lambdabar)^D c^E + lambdabar^{aD} d_{+a} c^E ]);
 g^3 (lambdabar, V, c): each box (gaugino line, gluon line, ghost line bar/hat) fitted on
   Za = g^1 part of P1 (i.e. F F [V_{+a}, lambdabar^a]^d c^e),  Zb = F F lambdabar^{a d} [V_{+a}, c]^e,
   and on the three chain colours X_gaugino = chain(A-c-lambdabar-V-B), X_gluon = chain(A-c-V-lambdabar-B),
   X_ghost = chain(A-V-c-lambdabar-B) times the unique Lorentz structure V_{+a} lambdabar^a c.
-> out/cf_fit.json"""
import json, warnings
import numpy as np
import lib36 as L, ops36 as O
import ana_open3 as A3
warnings.filterwarnings("ignore")
d = json.load(open(L.OUT / "cf_offshell.json"))
e2 = [("L", 0, "C"), ("c", 1, "E")]
e3 = [("L", 0, "C"), ("V", 1, "D"), ("c", 2, "E")]
FREE2 = ["A", "B", "C", "E"]; FREE3 = ["A", "B", "C", "D", "E"]


def colFF(x, y):      # x: lambdabar-side index (D), y: ghost-side index (E):  F_{A y u} F_{B x u}
    u = O.fresh(); return [("F", "A", y, u), ("F", "B", x, u)]


P1 = O.pair(O.Elam(), O.ghost(), colFF)
P2 = O.eps_pair(lambda a: O.lbN(a), lambda b: O.d(O.ghost(), "+", b), colFF)
P2cov = O.eps_pair(lambda a: O.lbN(a), lambda b: O.nabla(O.ghost(), "+", b), colFF)


def VL():
    def f(lab):
        out = []
        for (a, b), e in O.EPS.items():
            out += [(e * k, c, fs) for (k, c, fs) in O.bracket(O.Vp(a), O.lbN(b))(lab)]
        return out
    return f


def chain3(order):
    """chain colour over (c, lambdabar, V) in the given A..B order, Lorentz V_{+a} lambdabar^a c"""
    def f(_lab=None):
        out = []
        for (a, b), e in O.EPS.items():
            xv, xl, xc = O.fresh(), O.fresh(), O.fresh()
            lab = {"V": xv, "L": xl, "c": xc}
            p, m, q = (lab[k] for k in order)      # A - p - m - q - B
            colour = A3.chain(p, q, m)
            for (k1, c1, f1) in O.Vp(a)(xv):
                for (k2, c2, f2) in O.lbN(b)(xl):
                    for (k3, c3, f3) in O.ghost()(xc):
                        out.append((e * k1 * k2 * k3, colour + c1 + c2 + c3, f1 + f2 + f3))
        return out
    return f


def one_site(ck):
    return any("A" in p for p in ck[1]) or A3.is_one_site(ck)


def group(ch, extra=None):
    two, one, fam = {}, {}, {}
    for src in [ch] + ([extra] if extra else []):
        for lab, ent in d[src].items():
            cd = L.to_cdict(ent)
            seq = lab.split(" :: ")[0]
            terms = lab.split(" :: ")[1].split(",")
            for ck, e in cd.items():
                if one_site(ck):
                    one = L.add_cdict(one, {ck: e})
                else:
                    two = L.add_cdict(two, {ck: e})
                    hats = "".join("h" if "hat" in t else "b" for t in terms[1:])
                    vs = sorted(seq.split("|"))
                    name = {("gg", "gg", "gh"): "gaugino-line box", ("3g", "gg", "gh"): "gluon-line box (3g)",
                            ("gg", "gh", "gh"): "ghost-line box"}.get(tuple(vs), "other:" + seq)
                    if name == "ghost-line box":
                        name += " (all bar)" if "hat" not in lab else " (hat gluon)"
                    fam[name] = L.add_cdict(fam.get(name, {}), {ck: e})
    return two, one, fam


out = {}
two2, one2, fam2 = group("g2_Lc", "g2_Lc_D0")
syms2 = L.syms_for(e2)
b2 = [("P1 (nabla lambdabar) c", O.me(P1, e2)), ("P2 lambdabar d c", O.me(P2, e2))]
r, mx, nr, ny = L.fit(two2, [b for _, b in b2], FREE2, syms2)
out["g2_two_site"] = dict(coeffs={n: str(L.qround(x)) for (n, _), x in zip(b2, r)}, resid=mx, norm=ny)
print("g2 two-site:", out["g2_two_site"], flush=True)
two3, one3, fam3 = group("g3_LVc", "g3_LVc_D0")
syms3 = L.syms_for(e3)
basisZ = [("Za = FF [V,lb] c", O.me(O.pair(VL(), O.ghost(), colFF), e3)),
          ("Zb = FF lb^a [V_a, c]", O.me(P2cov, e3))]
basisX = [("X_gaugino chain(A-c-lb-V-B)", O.me(chain3(("c", "L", "V")), e3)),
          ("X_gluon chain(A-c-V-lb-B)", O.me(chain3(("c", "V", "L")), e3)),
          ("X_ghost chain(A-V-c-lb-B)", O.me(chain3(("V", "c", "L")), e3))]
res3 = {}
for f, cd in sorted(fam3.items()) + [("TWO-SITE TOTAL", two3)]:
    rz, mxz, _, ny = L.fit(cd, [b for _, b in basisZ], FREE3, syms3)
    rx, mxx, _, _ = L.fit(cd, [b for _, b in basisX], FREE3, syms3)
    res3[f] = dict(on_Z={n: str(L.qround(x)) for (n, _), x in zip(basisZ, rz)}, resid_Z=mxz,
                   on_chains={n: str(L.qround(x)) for (n, _), x in zip(basisX, rx)}, resid_chains=mxx, norm=ny)
    print(f, res3[f], flush=True)
out["g3"] = res3
# Za expressed on the chain basis (to read the article's 'Jacobi' statement)
rz, mx, _, _ = L.fit(basisZ[0][1], [b for _, b in basisX], FREE3, syms3)
out["Za_on_chains"] = {n: str(L.qround(x)) for (n, _), x in zip(basisX, rz)}
print("Za on chains:", out["Za_on_chains"], mx)
json.dump(out, open(L.OUT / "cf_fit.json", "w"), indent=1)
