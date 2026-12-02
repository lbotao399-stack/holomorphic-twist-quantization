#!/usr/bin/env python3
"""Ch3-3: off-shell derivative patterns (run_deriv.py).  For every pattern d_+^I X_A d_+^J Y_B and every channel:
 - NONBPS: norm of all terms containing lambda_a, V_-, or any p_- (general four-dimensional momenta, p1.p2 != 0);
 - EOM:    the part proportional to the lambda_- equation of motion  E = d_{+a} lambdabar^a  on some leg
           (= s_0 of a local lambda^dd_- operator), separated by the on-shell substitution lambdabar_a -> u p_{+a};
 - CLASS:  the on-shell remainder, compared with the same pattern evaluated at p_- = 0 (the lemma's restriction).
-> out/deriv_fit.json"""
import json, warnings
import numpy as np, sympy as sp
import lib36 as L
warnings.filterwarnings("ignore")
d = json.load(open(L.OUT / "deriv_offshell.json"))
u = sp.symbols("u0 u1")


def onshell(expr, ext):
    sub = {}
    for j, (f, _, _) in enumerate(ext):
        if f == "L":
            sub[L.LEGS[j]["L"][2]] = u[j] * L.LEGS[j]["p"][0]
            sub[L.LEGS[j]["L"][3]] = u[j] * L.LEGS[j]["p"][1]
    return sp.expand(expr.subs(sub, simultaneous=True))


def pminus_zero(expr, ext):
    sub = {}
    for j in range(len(ext)):
        sub[L.LEGS[j]["p"][2]] = 0
        sub[L.LEGS[j]["p"][3]] = 0
    return sp.expand(expr.subs(sub, simultaneous=True))


CH = {"ff": [("L", 0, "C"), ("V", 1, "D")], "cf_Lc": [("L", 0, "C"), ("c", 1, "E")], "cf_LL": [("L", 0, "C"), ("L", 1, "D")]}
FREE = {"ff": ["A", "B", "C", "D"], "cf_Lc": ["A", "B", "C", "E"], "cf_LL": ["A", "B", "C", "D"]}
out = {}
for ch, pats in d.items():
    ext = CH[ch]
    syms = L.syms_for(ext) + list(u)
    for pat, fam in pats.items():
        tot = {}
        for lab, ent in fam.items():
            tot = L.add_cdict(tot, L.to_cdict(ent))
        if not tot:
            out[f"{ch} {pat}"] = "empty"
            continue
        nb = {k: L.nonbps_part(e, ext) for k, e in tot.items()}
        nb = {k: v for k, v in nb.items() if v != 0}
        bps = {k: L.bps_part(e, ext) for k, e in tot.items()}
        on = {k: onshell(e, ext) for k, e in bps.items()}
        n_tot = L.fit(tot, [], FREE[ch], syms)[3]
        n_nb = L.fit(nb, [], FREE[ch], syms)[3] if nb else 0.0
        on = {k: v for k, v in on.items() if v != 0}
        n_on = L.fit(on, [], FREE[ch], syms)[3] if on else 0.0
        diffp = {k: sp.expand(e - pminus_zero(e, ext)) for k, e in tot.items()}
        diffp = {k: v for k, v in diffp.items() if v != 0}
        n_pm = L.fit(diffp, [], FREE[ch], syms)[3] if diffp else 0.0
        out[f"{ch} {pat}"] = dict(norm_total=n_tot, norm_nonBPS=n_nb, norm_p_minus_dependence=n_pm, norm_onshell_class=n_on)
        print(ch, pat, out[f"{ch} {pat}"], flush=True)
json.dump(out, open(L.OUT / "deriv_fit.json", "w"), indent=1)
