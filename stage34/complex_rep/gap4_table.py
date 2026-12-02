#!/usr/bin/env python3
"""Stage 34 / complex_rep, gap 4: the operator-renormalization table in physical units, with the superspace
prediction, from out/ct_fit_NG2NT3.json and out/ct_analysis_NG2NT3.json.

Physical reading (units 1/16pi^2, one loop): for a log coefficient c of log L on the physical component of an operator
(phibar psi_+ for the Konishi family, phibar phibar, psi_+ psi_+), gamma = -2c (log L = -2 log mu, O[L] ~ L^{-gamma/2}).
On classes the Konishi family carries a factor 1/3 (class(phibar psi_+) = K/3): gamma = -6 c_class there.
Engine slice: |y|^2 := -y ybar (physical slice Wbar = W^dagger, see README), (Wbar W)^I_I = Wbar^{IKL} W_{IKL}.
Prediction (superspace structure, Yukawa part):
   gamma_I = (1/2)(Wbar W)^I_I;   gamma(phibar_I phibar_J) = gamma_I + gamma_J;   gamma(psihat psihat) likewise;
   Konishi family J_I = phibar_I psihat^I (no sum):  gamma(J_I) = (Wbar W)^I_I J_I + 2 sum_K (sum_L |W_IKL|^2) J_K.
Model NG = 2:  (Wbar W)_Q = (Wbar W)_Qt = 2|y|^2, (Wbar W)_S = 8|y|^2;  |W_{Q_i Qt_i S}| = |y|, |W_SSS| = 2|y|.
"""
import json
import sympy as sp

import cr_engine as CE

y, yb = CE.E.YSYM, CE.E.YBSYM
Y2 = sp.Symbol("|y|^2")


def phys(c, factor):
    """class/raw coefficient (string) -> gamma in units |y|^2 (sympy)"""
    v = sp.sympify(c, locals={"y": y, "ybar": yb})
    return sp.simplify(-factor * v.subs(y * yb, -Y2) if v != 0 else 0)


def main():
    fit = json.load(open(CE.OUT / "ct_fit_NG2NT3.json"))
    fam = fit["families"]
    rows = []
    # Konishi family: basis (K_Q, K_Qt, K_S), class units, factor 6
    pred = {"K_Q = phibar_{Q_i} psihat^{Q_i}": [2, 2, 4], "K_Qt = phibar_{Qt_i} psihat^{Qt_i}": [2, 2, 4],
            "K_S = phibar_S psihat^S": [2, 2, 16], "Konishi K = phibar_I psihat^I": [6, 6, 24],
            "B = K_Q - K_Qt (u(1)_B current)": [0, 0, 0]}
    for n, r in fam["Konishi family"].items():
        key = [k for k in r["Ahat'_O (eom-reduced)"] if k.startswith("coefficients")][0]
        gam = [phys(c, 6) for c in r["Ahat'_O (eom-reduced)"][key]]
        vert = [phys(c, 6) for c in r["A_O (vertex)"][key]]
        field = [sp.simplify(g - v) for g, v in zip(gam, vert)]
        ok = all(sp.simplify(g - p * Y2) == 0 for g, p in zip(gam, pred[n]))
        rows.append((n, "(K_Q, K_Qt, K_S)", vert, field, gam, [p * Y2 for p in pred[n]], ok, r["checks"]))
    predp = {"Mbar = phibar_{Q_i} phibar_{Qt_i}": [2, 0], "phibar_S^2": [0, 8]}
    for n, r in fam["phibar phibar family"].items():
        key = [k for k in r["Ahat'_O (eom-reduced)"] if k.startswith("coefficients")][0]
        gam = [phys(c, 2) for c in r["Ahat'_O (eom-reduced)"][key]]
        vert = [phys(c, 2) for c in r["A_O (vertex)"][key]]
        field = [sp.simplify(g - v) for g, v in zip(gam, vert)]
        ok = all(sp.simplify(g - p * Y2) == 0 for g, p in zip(gam, predp[n]))
        rows.append((n, "(Mbar, phibar_S^2)", vert, field, gam, [p * Y2 for p in predp[n]], ok, r["checks"]))
    # psihat psihat: physical component psi_+ psi_+ (raw); read from ct_analysis
    ca = json.load(open(CE.OUT / "ct_analysis_NG2NT3.json"))
    o = ca["operators"]["psihat^{Q_i} psihat^{Qt_i}"]
    raw = None
    for oc, ent in o["Ahat' by output colours"].items():
        for e in ent:
            if [f.split("(")[0] for f in e["fields"]] == ["psi_+", "psi_+"]:
                tree = [t for t in o["O tree by output colours"][oc] if [f.split("(")[0] for f in t["fields"]] == ["psi_+", "psi_+"]][0]
                raw = sp.sympify(e["coefficient"], locals={"y": y, "ybar": yb}) / sp.sympify(tree["coefficient"])
                break
        if raw is not None:
            break
    g_pp = phys(str(raw), 2)
    rows.append(("psihat^{Q_i} psihat^{Qt_i}", "(itself; psi_+ psi_+ component)", [0], [g_pp], [g_pp], [2 * Y2],
                 sp.simplify(g_pp - 2 * Y2) == 0, fam["psihat psihat"]["psihat^{Q_i} psihat^{Qt_i}"]["checks"]))
    print("| operator | basis | vertex A_O | field part | gamma (one loop, 1/16pi^2) | superspace prediction | agree | lock / eom |")
    print("|---|---|---|---|---|---|---|---|")
    out = []
    for n, b, v, f, gm, p, ok, chk in rows:
        print(f"| {n} | {b} | {v} | {f} | {gm} | {p} | {ok} | lock {chk.get('lock (L) M A_O - {A_S,O} - A_P = 0 on every component')}, "
              f"1/eps {chk.get('lock (D) at 1/eps')}, 2->1 exact {chk.get('2->1 logs are M-exact one-letter terms (A_1 = M Y_1)')} |")
        out.append({"operator": n, "basis": b, "vertex": [str(x) for x in v], "field": [str(x) for x in f],
                    "gamma": [str(x) for x in gm], "prediction": [str(x) for x in p], "agree": bool(ok),
                    "checks": chk})
    CE.dump(CE.OUT / "gap4_table.json", out)


if __name__ == "__main__":
    main()
