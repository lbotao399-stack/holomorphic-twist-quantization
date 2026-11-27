#!/usr/bin/env python3
"""Stage 25: collect every number of the DR-BMHV composite-operator calculation into results.json and LaTeX tables.

Inputs: out/s1_*.json (run_s1.py --xi2), out/ct_*.json (run_ct.py); the engine checks are recomputed here.
Outputs: results.json, report/tab_validation.tex, report/tab_classes.tex, report/tab_split.tex
"""
import json, sys
from pathlib import Path
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "stage24"))
import bmhv as B, model as MD, analyze as AN, compare as CP
from q1_tables import physical

g = sp.Symbol("g")
c1, c2 = sp.symbols("cc1 cc2")
REP = HERE / "report"
REP.mkdir(exist_ok=True)


def to_letters(e):
    return sp.expand(e.subs({CP.U[0]: sp.I / 2 * c1, CP.U[1]: sp.I / 2 * c2, CP.Ks[0]: c1, CP.Ks[1]: c2}, simultaneous=True))


def hk_true(X, Y, dX, dY, odd):
    h = CP.heat_kernel(X, Y, dX, dY).subs({CP.U[0]: sp.I / 2 * c1, CP.U[1]: sp.I / 2 * c2}, simultaneous=True)
    return sp.expand(-h if odd else h)


def as_class(expr):
    """letter expression -> {(E, E'): polynomial in bp, cp} as used by stage24 q1_tables.physical
    (monomial E(p1) E'(p2) in site order; c and f letters; momenta b = site 1, c = site 2)"""
    bp1, bp2, cp1, cp2 = sp.symbols("bp1 bp2 cp1 cp2")
    sub = {CP.B[0]: bp1, CP.B[1]: bp2, CP.Cm[0]: cp1, CP.Cm[1]: cp2}
    P = sp.Poly(sp.expand(expr), c1, c2, CP.Fs[0], CP.Fs[1])
    keymap = {(1, 1, 0, 0): ("c", "c"), (0, 1, 1, 0): ("b", "c"), (1, 0, 0, 1): ("c", "b")}
    out = {}
    for monom, coef in P.terms():
        out[keymap[monom]] = sp.expand(sp.sympify(coef).subs(sub, simultaneous=True))
    return out


def validation():
    eng = B.Engine(n_ext=1, emax=2)
    ring = B.Ring(MD.Model, eng)
    gg, g3, gh, D0 = MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon(), MD.delta0()
    res = {}
    # gaugino: ratio pole / tree, tree K = -i C pslash
    r = ring.run(gg, [gg], [("L", [1], "C"), ("L", [-1], "D")])
    (ck, d), = r.items()
    a = d[(0, 0, 0, 1, )][0] / 2 if (0, 0, 0, 1) in d else None
    tree = -1j * (MD.C4 @ MD.GAM[3])
    res["gaugino pole / tree (units g^2 F F/16pi^2 eps)"] = complex(np.round((a[np.abs(tree) > 0] / tree[np.abs(tree) > 0]).mean(), 10)).real
    # gluon: transverse with coefficient
    tot = 0
    for X, seq in [(gg, [gg]), (g3, [g3]), (gh, [gh])]:
        r = ring.run(X, seq, [("V", [1], "C"), ("V", [-1], "D")])
        for ck, d in r.items():
            tot = tot + d[(0, 2, 0, 0)][0] / 2
    res["gluon pole: coefficient of p^2 delta - p p (all loops)"] = float(np.round(tot[0, 0].real, 10))
    res["gluon pole: transverse (p_1 p_1 component vanishes)"] = bool(abs(tot[1, 1]) < 1e-12)
    r = ring.run(gh, [gh], [("cb", [1], "C"), ("c", [-1], "D")])
    (ck, d), = r.items()
    res["ghost pole / tree"] = float(np.round((d[(2, 0, 0, 0)][0] / 2 / (-1)).real, 10))
    # Delta_0 breaking V-lambda
    r = ring.run(D0, [gg], [("V", [1], "C"), ("L", [-1], "D")])
    (ck, d), = r.items()
    QV = MD.QV_bar_spinor()
    fin = -2 * d[(0, 2, 0, 0)][1]                      # p_1^2 coefficient: S_{mu j} = -(p^2 delta - p p) QV
    S = np.zeros((4, 4), dtype=complex)
    for mu in range(4):
        if mu != 1:
            S[mu] = -QV[mu]
    mask = np.abs(S) > 1e-12
    res["Delta_0 breaking: X in LIM[Delta_0].Gamma = X (d_M F_MN)(i Xi C gamma_N Lambda), units g^2 F F/16pi^2"] = \
        float(np.round((fin[mask] / S[mask]).real.mean(), 10))
    res["Delta_0 pole (n^0) in V-lambda: max |coef|"] = float(max(np.abs(v[0]).max() for v in d.values() if 0 in v))
    eng3 = B.Engine(n_ext=3, emax=0)
    ring3 = B.Ring(MD.Model, eng3)
    r = ring3.run(D0, [gg, gg], [("L", [1, 0, 0], "C"), ("L", [0, 1, 0], "D"), ("L", [-1, -1, 0], "E")])
    res["Delta_0 breaking in the lambda^3 channel: max |coef|"] = float(max([np.abs(a).max() for d in r.values() for dd in d.values() for a in dd.values()] + [0]))
    return res


ROWS = [("f f", "ff", ["g2_LV"], 1, "b", "b", "", "", False),
        ("f lb_1", "flb0", ["g2_LL"], sp.Rational(1, 1), "b", "c", "", "1", True),
        ("f lb_2", "flb1", ["g2_LL"], 1, "b", "c", "", "2", True),
        ("lb_1 f", "lbf0", ["g2_LL"], 1, "c", "b", "1", "", True),
        ("lb_2 f", "lbf1", ["g2_LL"], 1, "c", "b", "2", "", True),
        ("f dc_1", "fdc0", ["g2_Lc", "g2_LL"], 1, "b", "c", "", "1", True),
        ("f dc_2", "fdc1", ["g2_Lc", "g2_LL"], 1, "b", "c", "", "2", True),
        ("dc_1 f", "dcf0", ["g2_Lc", "g2_LL"], 1, "c", "b", "1", "", True),
        ("dc_2 f", "dcf1", ["g2_Lc", "g2_LL"], 1, "c", "b", "2", "", True),
        ("f c", "fc", ["g2_Lc", "g2_LL"], 1, "b", "c", "", "", True),
        ("c f", "cf", ["g2_Lc", "g2_LL"], 1, "c", "b", "", "", True)]


def classes():
    out = {}
    for name, op, chs, mult, X, Y, dX, dY, odd in ROWS:
        parts = {}
        tot = 0
        for ch in chs:
            for part in (["E"] if op == "ff" else ["E", "Delta0", "E_xi2", "Delta0_xi2"]):
                try:
                    d, _ = CP.site_density(op, ch, parts=[part])
                except Exception:
                    continue
                v = sp.expand(to_letters(d))
                if v != 0:
                    parts[f"{ch}:{part}"] = v
                    tot += v
        tot = sp.expand(tot)
        lam = name.startswith("f lb") or name.startswith("lb")
        hk = hk_true(X, Y, dX, dY, odd)
        if lam:
            hk = sp.expand(hk / 2)                     # lambdabar_a = (1/2) d_{+a} c
        out[name] = dict(dr=tot, hk=hk, parts=parts, equal=sp.expand(tot - hk) == 0, odd=odd)
    return out


def tex_letters(e):
    """coefficient x moment x eps(b,c) x letters, in the notation of the text"""
    e = sp.expand(e)
    if e == 0:
        return "0"
    eps = CP.B[0] * CP.Cm[1] - CP.B[1] * CP.Cm[0]
    if e.has(CP.Fs[0]) or e.has(CP.Fs[1]):
        L, Ltex = CP.Fs[0] * c2 - CP.Fs[1] * c1, r"\big(\mathfrak f(p_1)\,c(p_2)-c(p_1)\,\mathfrak f(p_2)\big)"
    else:
        L, Ltex = c1 * c2, r"c(p_1)\,c(p_2)"
    r = sp.factor(sp.cancel(e / (eps * L)))
    assert not r.has(c1) and not r.has(c2) and not r.has(CP.Fs[0]), (e, r)
    num, rest = r.as_independent(CP.B[0], CP.B[1], CP.Cm[0], CP.Cm[1])
    num = sp.nsimplify(num / g ** 2)
    rest_tex = "" if rest == 1 else "(" + sp.latex(sp.expand(rest)).replace("B_{1}", "b_1").replace("B_{2}", "b_2") \
        .replace("C_{1}", "c_1").replace("C_{2}", "c_2") + ")"
    if num == 1:
        ntex = "g^2"
    elif num == -1:
        ntex = "-g^2"
    else:
        sgn = "-" if (num.could_extract_minus_sign()) else ""
        a = -num if sgn else num
        nu = sp.numer(a)
        nut = "" if nu == 1 else sp.latex(nu).replace("i", r"\ii") + " "
        ntex = sgn + r"\tfrac{" + nut + "g^2}{" + sp.latex(sp.denom(a)) + "}"
    return f"{ntex}\\,{rest_tex}\\,\\varepsilon(b,c)\\,{Ltex}"


def main():
    res = {"validation": validation()}
    cl = classes()
    res["classes (letters, units N/16pi^2 per face; site 1 = first input letter)"] = {
        k: {"DR": str(sp.factor(v["dr"])), "heat kernel": str(sp.factor(v["hk"])), "equal": v["equal"],
            "DR parts": {p: str(sp.factor(x)) for p, x in v["parts"].items()}} for k, v in cl.items()}
    res["all equal"] = all(v["equal"] for v in cl.values())
    # physical form (stage24 convention) of the DR classes
    phys = {}
    for k, v in cl.items():
        try:
            phys[k] = [[str(cf), t] for cf, t in physical(as_class(v["dr"]), False, unit=1)]
        except Exception as e:
            phys[k] = str(e)
    res["physical form of the DR class (units N/16pi^2, s_1 itself)"] = phys
    json.dump(res, open(HERE / "results.json", "w"), indent=1)
    # tables
    V = res["validation"]
    with open(REP / "tab_validation.tex", "w") as f:
        f.write("\\begin{tabular}{@{}lll@{}}\\toprule\nquantity & engine & expected\\\\\\midrule\n")
        f.write(f"gaugino self-energy pole / tree & ${V['gaugino pole / tree (units g^2 F F/16pi^2 eps)']:g}$ & $1$ ($Z_\\lambda=1-\\hat\\epsilon$)\\\\\n")
        f.write(f"gluon pole, coefficient of $p^2\\delta-pp$ & ${V['gluon pole: coefficient of p^2 delta - p p (all loops)']:g}$ & $\\tfrac53-\\tfrac23=1$ ($Z_V=1+\\hat\\epsilon$)\\\\\n")
        f.write(f"ghost self-energy pole / tree & ${V['ghost pole / tree']:g}$ & $-\\tfrac12$ ($Z_c=1+\\tfrac12\\hat\\epsilon$)\\\\\n")
        x = sp.nsimplify(V['Delta_0 breaking: X in LIM[Delta_0].Gamma = X (d_M F_MN)(i Xi C gamma_N Lambda), units g^2 F F/16pi^2'])
        f.write(f"$\\mathrm{{LIM}}[\\Delta_0]\\cdot\\Gamma$ in $V\\lambda$: $X$ & ${sp.latex(x)}$ & $\\tfrac23$, i.e.\\ $b-a=\\tfrac{{c_2}}{{24\\pi^2}}$\\\\\n")
        f.write(f"pole of $[\\Delta_0]\\cdot\\Gamma$ in $V\\lambda$ & ${V['Delta_0 pole (n^0) in V-lambda: max |coef|']:g}$ & $0$ (Fierz-evanescent)\\\\\n")
        f.write(f"$[\\Delta_0]\\cdot\\Gamma$ in $\\lambda\\lambda\\lambda$ & ${V['Delta_0 breaking in the lambda^3 channel: max |coef|']:g}$ & $0$\\\\\n\\bottomrule\\end{{tabular}}\n")
    names = {"f f": r"$\mathfrak f\,\mathfrak f$", "f lb_1": r"$\mathfrak f\,\bar\lambda_{\dot+}$", "f lb_2": r"$\mathfrak f\,\bar\lambda_{\dot-}$",
             "lb_1 f": r"$\bar\lambda_{\dot+}\,\mathfrak f$", "lb_2 f": r"$\bar\lambda_{\dot-}\,\mathfrak f$",
             "f dc_1": r"$\mathfrak f\,\partial_{+\dot+}c$", "f dc_2": r"$\mathfrak f\,\partial_{+\dot-}c$",
             "dc_1 f": r"$\partial_{+\dot+}c\,\mathfrak f$", "dc_2 f": r"$\partial_{+\dot-}c\,\mathfrak f$",
             "f c": r"$\mathfrak f\,c$", "c f": r"$c\,\mathfrak f$"}
    with open(REP / "tab_classes.tex", "w") as f:
        f.write("\\begin{tabular}{@{}lll@{}}\\toprule\npair $XY$ & DR-BMHV class of $s_1(XY)$ & equal to heat kernel\\\\\\midrule\n")
        for k, v in cl.items():
            f.write(f"{names[k]} & ${tex_letters(v['dr'])}$ & {'yes' if v['equal'] else 'NO'}\\\\\n")
        f.write("\\bottomrule\\end{tabular}\n")
    with open(REP / "tab_split.tex", "w") as f:
        f.write("\\begin{tabular}{@{}lll@{}}\\toprule\npair & part & contribution to the class\\\\\\midrule\n")
        lab = {"g2_LV:E": r"$[E_O]$", "g2_LL:E": r"$[E_O]$", "g2_LL:Delta0": r"$[\Delta_0\otimes O]$",
               "g2_Lc:E": r"$[E_O]$, $O(\xi)$", "g2_LL:E_xi2": r"$[E_O]$ + mixing, $O(\xi^2)$"}
        for k in ("f f", "f lb_1", "lb_1 f", "f dc_1", "f c"):
            for p, x in cl[k]["parts"].items():
                f.write(f"{names[k]} & {lab.get(p, p)} & ${tex_letters(x)}$\\\\\n")
        f.write("\\bottomrule\\end{tabular}\n")
    print(json.dumps(res["validation"], indent=1))
    for k, v in cl.items():
        print(k, v["equal"], sp.factor(v["dr"]))
    print("ALL EQUAL:", res["all equal"])


if __name__ == "__main__":
    main()
