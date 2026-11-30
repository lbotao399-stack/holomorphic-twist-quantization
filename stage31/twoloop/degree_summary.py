"""Summarize out/generic_d*.json: the set of ratios W(2p)/W(p) per row (16 = degree 4)."""
import json, glob, sympy as sp
g = sp.Symbol("g"); y = sp.Symbol("ybar")
out = {}
for f in sorted(glob.glob("out/generic_d*.json")):
    r = json.load(open(f))
    for tag, row in r["rows"].items():
        vals = set()
        for k, v in row["ratio W(2p)/W(p)"].items():
            if v in ("0/0", "x/0"):
                vals.add(v)
            else:
                vals.add(round(complex(sp.N(sp.sympify(v, locals={"I": sp.I, "g": g, "ybar": y}).subs({g: 1, y: 1}))).real, 9))
        out[f"d{r['index']} | {tag}"] = {"ratios": sorted(map(str, vals)), "nonzero": row["nonzero"]}
json.dump(out, open("out/degree_summary.json", "w"), indent=1)
for k, v in out.items():
    print(k, v)
