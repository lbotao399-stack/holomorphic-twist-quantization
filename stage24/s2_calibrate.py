#!/usr/bin/env python3
"""Stage 24 (s_2, step 1): calibrate the twisted fan formula of Stages 15/16 against the manuscript-action densities.

Stage 15 Q_1 on adjacent letters:  X Y -> sum rule15(XY->EE') eps(k,k') int_{0<=x<=y<=1}  (units N/16pi^2,
letters c, b, g, be; superpotential coupling lam), with the current assignment q = (1-x)k + (1-y)k', q' = xk + yk',
which is the cell alpha + beta <= 1 of q1_formula.py (x = alpha, y = 1 - beta).
Manuscript density (q1_density.json): coefficient D(XY->EE') of eps(b,c) E(p1) E'(p2) per face (raw, odd operators
with the odd source eta).

Ansatz: letters X_15 = s_X X_ours, lam = ell * ybar, one overall constant C and one sign for odd operators:
    D(XY->EE') = C * sigma_odd(XY) * rule15(XY->EE') * s_X s_Y / (s_E s_E')      (lam -> ell ybar).
All 16 ordered pairs, all outputs, zero entries included.  Solved exactly; the residual of every equation is reported.
Writes stage24/s2_calibration.json
"""
from pathlib import Path
import json, sys, itertools
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage15"))
import qops as QO

LET = ["c", "b", "g", "be"]
g, ybar = sp.symbols("g ybar")
dens = json.load(open(ROOT / "stage24" / "q1_density.json"))["pairs"]
PAR = {"c": 1, "b": 0, "g": 0, "be": 1}

sc, sb, sg, sbe, C, ell, sig = sp.symbols("s_c s_b s_g s_be C ell sigma")
s = {"c": sc, "b": sb, "g": sg, "be": sbe}


def ours(X, Y):
    e = dens[f"{X} {Y}"]["GS"]["D (order 0, coefficient of eps(b,c) E(p1) E'(p2), one face)"]
    return {tuple(k.split()): sp.sympify(v, locals={"I": sp.I, "g": g, "ybar": ybar}) for k, v in e.items()}


eqs, table = [], {}
for X, Y in itertools.product(LET, repeat=2):
    rule = QO.planar_bracket(X, Y)
    D = ours(X, Y)
    odd = (PAR[X] + PAR[Y]) % 2
    for EE in set(rule) | set(D):
        r = sp.sympify(rule.get(EE, 0)).subs(QO.lam, ell * ybar)
        pred = C * (sig if odd else 1) * r * s[X] * s[Y] / (s[EE[0]] * s[EE[1]])
        lhs = D.get(EE, 0)
        table[f"{X} {Y} -> {EE[0]} {EE[1]}"] = {"stage15 rule": str(rule.get(EE, 0)), "manuscript D": str(lhs)}
        eqs.append((f"{X} {Y} -> {EE[0]} {EE[1]}", sp.expand(lhs - pred)))

# Q_0 on the letters from the manuscript action (s2_q0_letters.py), same map:  Q0_ours(X) = S15(X->EE') s_X/(s_E s_E')
q0 = json.load(open(ROOT / "stage24" / "s2_q0_letters.json"))
for X in LET:
    got = {tuple(k.split()): sp.sympify(v, locals={"I": sp.I, "g": g, "ybar": ybar}) for k, v in q0[X]["{X, I}"].items()}
    S15 = QO.S[X]
    for EE in set(S15) | set(got):
        r = sp.sympify(S15.get(EE, 0)).subs(QO.lam, ell * ybar)
        eqs.append((f"Q0 {X} -> {EE[0]} {EE[1]}", sp.expand(got.get(EE, 0) - r * s[X] / (s[EE[0]] * s[EE[1]]))))
        table[f"Q0 {X} -> {EE[0]} {EE[1]}"] = {"stage15 rule": str(S15.get(EE, 0)), "manuscript D": str(got.get(EE, 0))}
# unknowns may depend on g: solve with g symbolic; equations are polynomial in ybar
fit_eqs = []
for _, e in eqs:
    e = sp.expand(sp.together(e).as_numer_denom()[0])
    fit_eqs.extend(sp.Poly(e, ybar).coeffs() if e != 0 else [])
sols = sp.solve(fit_eqs, [C, sc, sb, sg, sbe, ell, sig], dict=True)
out = {"ansatz": __doc__.split("Ansatz:")[1].split("All 16")[0].strip(), "pairs/outputs compared": len(eqs),
       "solutions": [{str(k): str(v) for k, v in so.items()} for so in sols], "table": table}
ok = []
for so in sols:
    so = dict(so)
    res = {name: str(sp.simplify(e.subs(so))) for name, e in eqs}
    good = all(v == "0" for v in res.values())
    ok.append(good)
    out.setdefault("residuals", []).append({k: v for k, v in res.items() if v != "0"})
out["every equation satisfied by a solution"] = any(ok)
json.dump(out, open(ROOT / "stage24" / "s2_calibration.json", "w"), indent=1)
print("equations:", len(eqs), " solutions:", out["solutions"])
print("all satisfied:", ok)
for r in out.get("residuals", [])[:2]:
    print("residuals:", list(r.items())[:6])
