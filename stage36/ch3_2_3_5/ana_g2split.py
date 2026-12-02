#!/usr/bin/env python3
"""Ch3-2 (3): Table 3.1 rows (a1), (a2), (b1) at order g^2 on kappa fhat fhat, per diagram, in article units
(coefficients of T1 = (nabla f).lambdabar, T2 = f.E, T3 = V.nabla E, units g^2 C_2/16 pi^2), and the g^3 boxes split by
vertex content.  -> out/g2split.json"""
import json, warnings
import lib36 as L
import ana_glue as G
warnings.filterwarnings("ignore")
scale = -0.25 * G.C2
out = {}
for ch, ext, free, nb in [("g2_LV", G.ext2, ["C", "D"], 3), ("g3_LVV", G.ext3, ["C", "D", "E"], 3)]:
    basis = G.mes(ext)[:nb]
    syms = L.syms_for(ext)
    groups = {}
    for lab, ent in G.d[ch].items():
        seq, terms, _ = lab.split(" :: ")
        X = terms.split(",")[0]
        ins = {"Ef_lin*f_lin": "E_lin x f_lin", "f_lin*Ef_lin": "E_lin x f_lin", "Ef_nl*f_lin": "E_nl x f_lin",
               "f_lin*Ef_nl": "E_nl x f_lin", "Ef_lin*f_nl": "E_lin x f_nl", "f_nl*Ef_lin": "E_lin x f_nl",
               "Ef_nl*f_nl": "E_nl x f_nl", "f_nl*Ef_nl": "E_nl x f_nl"}[X]
        key = "|".join(sorted(seq.split("|"))) + " [" + ins + "]"
        groups[key] = L.add_cdict(groups.get(key, {}), G.kappa(L.to_cdict(ent)))
    tab = {}
    for k, cd in sorted(groups.items()):
        r, mx, nr, ny = L.fit(cd, [b for _, b in basis], free, syms)
        tab[k] = dict(T1=str(L.qround(r[0] / scale)), T2=str(L.qround(r[1] / scale)), T3=str(L.qround(r[2] / scale)), resid=round(mx, 14))
        print(ch, k, tab[k])
    out[ch] = tab
json.dump(out, open(L.OUT / "g2split.json", "w"), indent=1)
