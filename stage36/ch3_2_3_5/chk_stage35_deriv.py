#!/usr/bin/env python3
"""Ch3-3 cross-check: the off-shell derivative data (run_deriv.py), restricted to the BPS plane and to on-shell
lambdabar, against the independent Stage 35 per-diagram reading (stage35/ch03_explicit/out/ff_deriv_perdiag.json,
two-site colour structures, on-shell lambdabar = u0 b).  -> out/chk_stage35_deriv.json"""
import json
import sympy as sp
import lib36 as L
d = json.load(open(L.OUT / "deriv_offshell.json"))
s35 = json.load(open(L.ROOT / "stage35" / "ch03_explicit" / "out" / "ff_deriv_perdiag.json"))
b1, b2, c1, c2, u0, VB1, VB2 = sp.symbols("b1 b2 c1 c2 u0 VB1 VB2")
LG = L.LEGS
sub = {LG[0]["p"][0]: b1, LG[0]["p"][1]: b2, LG[1]["p"][0]: c1, LG[1]["p"][1]: c2, LG[0]["p"][2]: 0, LG[0]["p"][3]: 0,
       LG[1]["p"][2]: 0, LG[1]["p"][3]: 0, LG[1]["V"][0]: VB1, LG[1]["V"][1]: VB2, LG[1]["V"][2]: 0, LG[1]["V"][3]: 0,
       LG[0]["L"][2]: u0 * b1, LG[0]["L"][3]: u0 * b2, LG[0]["L"][0]: 0, LG[0]["L"][1]: 0}
out = {}
for pat, fam in d["ff"].items():
    if pat not in s35:
        continue
    mine = {}
    for lab, ent in fam.items():
        for ck, v in ent.items():
            c = L.ck_load(ck)
            if c[1]:
                continue                     # one-site
            key = json.dumps([[list(f) for f in c[0]], []])
            mine[key] = sp.expand(mine.get(key, 0) + sp.sympify(v["fin"]).subs(sub, simultaneous=True))
    theirs = {}
    for k, v in s35[pat].items():
        dn, ck = eval(k)
        theirs[ck] = sp.expand(theirs.get(ck, 0) + sp.sympify(v))
    # canonicalize colour keys of mine to Stage 35 form (x0 dummy names)
    ok = True
    for ck in set(mine) | set(theirs):
        a = mine.get(ck, 0); b = theirs.get(ck, 0)
        if sp.expand(a - b) != 0:
            ok = False
    out[pat] = dict(match=ok, keys_mine=sorted(mine), keys_stage35=sorted(theirs))
    print(pat, ok)
json.dump(out, open(L.OUT / "chk_stage35_deriv.json", "w"), indent=1)
