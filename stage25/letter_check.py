"""DR vs heat-kernel two-site classes in twisted-letter form (c, frak f), all pure-SYM pairs computed."""
import sympy as sp, compare as CP, analyze as AN
c1, c2 = sp.symbols("cc1 cc2")
def to_letters(e):
    return sp.expand(e.subs({CP.U[0]: sp.I/2*c1, CP.U[1]: sp.I/2*c2, CP.Ks[0]: c1, CP.Ks[1]: c2}, simultaneous=True))
def hk(X, Y, dX, dY, odd):
    h = CP.heat_kernel(X, Y, dX, dY)
    h = h.subs({CP.U[0]: sp.I/2*c1, CP.U[1]: sp.I/2*c2}, simultaneous=True)
    return sp.expand(-h if odd else h)      # s_1 = -(eta coefficient) for odd operators
rows = [("f f", "ff", ["g2_LV"], 1, "b","b","","", False),
        ("2 f lb_1", "flb0", ["g2_LL"], 2, "b","c","","1", True), ("2 f lb_2", "flb1", ["g2_LL"], 2, "b","c","","2", True),
        ("2 lb_1 f", "lbf0", ["g2_LL"], 2, "c","b","1","", True), ("2 lb_2 f", "lbf1", ["g2_LL"], 2, "c","b","2","", True),
        ("f dc_1", "fdc0", ["g2_Lc", "g2_LL"], 1, "b","c","","1", True), ("f dc_2", "fdc1", ["g2_Lc", "g2_LL"], 1, "b","c","","2", True),
        ("dc_1 f", "dcf0", ["g2_Lc", "g2_LL"], 1, "c","b","1","", True), ("dc_2 f", "dcf1", ["g2_Lc", "g2_LL"], 1, "c","b","2","", True),
        ("f c", "fc", ["g2_Lc", "g2_LL"], 1, "b","c","","", True), ("c f", "cf", ["g2_Lc", "g2_LL"], 1, "c","b","","", True)]
out = {}
for name, op, chs, mult, X, Y, dX, dY, odd in rows:
    dr = 0
    parts = {}
    for ch in chs:
        d, _ = CP.site_density(op, ch)
        parts[ch] = sp.factor(sp.expand(mult * to_letters(d)))
        dr += sp.expand(mult * to_letters(d))
    dr = sp.expand(dr)
    h = hk(X, Y, dX, dY, odd)
    ratio = sp.simplify(dr / h) if h != 0 else None
    out[name] = (dr, h, ratio)
    print(f"{name:10s} DR: {str(sp.factor(dr)):55s} HK: {str(sp.factor(h)):55s} DR/HK = {ratio}")
    if len(chs) > 1:
        print(f"{'':10s}   channels:", {k: str(v) for k, v in parts.items()})

import json
json.dump({k: {"DR": str(sp.factor(v[0])), "heat kernel": str(sp.factor(v[1])), "DR/HK": str(v[2])} for k, v in out.items()},
          open("letter_check.json", "w"), indent=1)
