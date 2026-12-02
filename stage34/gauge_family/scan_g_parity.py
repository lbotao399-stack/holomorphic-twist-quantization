#!/usr/bin/env python3
"""C135 conversion check: list every sigma-dependent coefficient (op, s0, bulk outputs) with a term odd in g.
C135 = C111 with g -> -g, so only such terms would change sign."""
import glob, json, sys
import sympy as sp

g = sp.Symbol("g")
LOC = {"I": sp.I, "sqrt": sp.sqrt}


def walk(x, path, out):
    if isinstance(x, dict):
        if "coefficient" in x and "fields" in x:
            c = sp.expand(sp.sympify(str(x["coefficient"]).replace("unused", "sigma"), locals=LOC))
            odd = sp.expand((c - c.subs(g, -g)) / 2)
            if odd != 0:
                out.append((path, x["fields"], str(odd)))
            return
        for k, v in x.items():
            walk(v, path + "/" + str(k), out)
    elif isinstance(x, list):
        for v in x:
            walk(v, path, out)


res = {}
files = sorted(glob.glob("out/opsig_*.json") + glob.glob("out/s0sig_*.json") + glob.glob("out/bulksig_*.json")
               + glob.glob("out/bulkpost_*.json"))
for f in files:
    d = json.load(open(f))
    out = []
    walk({k: v for k, v in d.items() if k.startswith(("delta", "2to1", "per_variant", "A_S", "B_S", "dA", "delta_F", "F"))
          or isinstance(v, list)}, "", out)
    res[f] = len(out)
    if out:
        print(f, len(out), out[:3])
print({k: v for k, v in res.items()})
print("files scanned", len(files), "with odd-g terms:", sum(1 for v in res.values() if v))
json.dump(res, open("out/g_parity_scan.json", "w"), indent=1)
