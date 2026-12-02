#!/usr/bin/env python3
"""Ch3-2 discrepancy (stage35/ch03_explicit README): poles of the glueball O = kappa frak f frak f = -1/4 kappa fhat fhat.
Singular identity (eq:bmhv-sing-cancel with eq:bmhv-sct-full, bracket of sec2_primer eq. (primer-bv-ops)):
  O^CT = -(3/2) eps-hat g d_g O + (1/2) eps-hat V d_V O + (closed),  so with pole = -O^CT,
  pole_VV = pi2 * O_VV,  pole_VVV = pi3 * O_VVV  (O_VVV = full order-g part of O),  pi3 - pi2 = +1  (units eps-hat).
eps-hat = g^2 C_2/(16 pi^2 eps): engine poles (units 1/(16 pi^2 eps), g = 1) are divided by C2_ENG = -6.
Stage 35 divided by +6.  -> out/ct_fit.json"""
import json, warnings
import numpy as np, sympy as sp
import lib36 as L, ops36 as O
import ana_glue as G
warnings.filterwarnings("ignore")
d = json.load(open(L.OUT / "ct_offshell.json"))
C2 = L.C2_ENG()
e2 = [("V", 0, "C"), ("V", 1, "D")]; e3 = [("V", 0, "C"), ("V", 1, "D"), ("V", 2, "E")]
ff = O.scale(O.contract(O.fN(), O.fN()), -0.25)      # kappa frak f frak f
out = {"C2_ENG": C2}
for ch, ext, free in [("g2_VV", e2, ["C", "D"]), ("g3_VVV", e3, ["C", "D", "E"])]:
    syms = L.syms_for(ext)
    tot = {}
    for lab, ent in d[ch].items():
        tot = L.add_cdict(tot, G.kappa(L.to_cdict(ent, "pole")))
    tree = O.me(ff, ext)
    bps = {ck: L.bps_part(e, ext) for ck, e in tot.items()}
    bps = {k: v for k, v in bps.items() if v != 0}
    nb = {ck: L.nonbps_part(e, ext) for ck, e in tot.items()}
    nb = {k: v for k, v in nb.items() if v != 0}
    r, mx, nr, ny = L.fit(bps, [tree], free, syms)
    out[ch] = dict(pole_over_tree_engine=str(L.qround(r[0])), resid_bps=mx,
                   pi_stage35_convention=str(L.qround(r[0] / 6)), pi_correct=str(L.qround(r[0] / C2)),
                   nonBPS_pole_norm=(L.fit(nb, [], free, syms)[3] if nb else 0.0))
    print(ch, out[ch], flush=True)
pi2 = complex(sp.sympify(out["g2_VV"]["pi_correct"])); pi3 = complex(sp.sympify(out["g3_VVV"]["pi_correct"]))
out["pi3_minus_pi2_correct"] = str(L.qround(pi3 - pi2))
p2s = complex(sp.sympify(out["g2_VV"]["pi_stage35_convention"])); p3s = complex(sp.sympify(out["g3_VVV"]["pi_stage35_convention"]))
out["pi3_minus_pi2_stage35"] = str(L.qround(p3s - p2s))
print("pi3 - pi2: correct C2 sign:", out["pi3_minus_pi2_correct"], " (prediction +1);  with C2 = +6:", out["pi3_minus_pi2_stage35"])
json.dump(out, open(L.OUT / "ct_fit.json", "w"), indent=1)
