#!/usr/bin/env python3
"""Stage 34 / complex_rep, gap 4: census of the one-loop operator counterterms on every open-colour two-letter
monomial (single attachment), from the unmarked graphs of cr_kernels.py (standard gauge G0):
  log(L/eps) coefficient A_O (triangle + quartic bubble), 1/eps coefficient B_O, 1/eps^2, 2->1 log (one output letter),
by coupling order (g^2, g y, g ybar, y ybar, ...) and by output field content.  Units 1/(16 pi^2), C111 engine
variables (orders odd in g flip sign in C135).
Usage: python3 ao_table.py -> out/ao_table.json and a markdown table on stdout"""
import glob, json, re
from collections import defaultdict
from pathlib import Path
import sympy as sp

import cr_engine as CE

E = CE.E
g, y, yb = E.GSYM, E.YSYM, E.YBSYM
LOC = {"I": sp.I, "sqrt": sp.sqrt}
for s_ in E.BASE:
    LOC[str(s_)] = s_
PAT = re.compile(r"(.+)\((-?\w+)\)")


def orders(c):
    out = set()
    for t in sp.Add.make_args(sp.expand(c)):
        pw = t.as_powers_dict()
        out.add("".join(f"{s}{'^' + str(pw[s]) if pw[s] > 1 else ''}" for s in (g, y, yb) if pw.get(s, 0)))
    return out


def main():
    res = {}
    print("| pair (file) | configs | A_O nonzero | orders of A_O | output fields of A_O | B_O (1/eps) | 1/eps^2 | 2->1 log orders | 2->1 output fields |")
    print("|---|---|---|---|---|---|---|---|---|")
    for p in sorted(glob.glob(str(CE.OUT / "kern_NG2NT3_*.json"))):
        d = json.load(open(p))
        X, dX, Y, dY = d["pair"]
        if dX or dY:
            continue
        st = defaultdict(set)
        nA, nB, nB2 = 0, 0, 0
        for key, conf in d["configs"].items():
            hasA = False
            for oc, rec in conf["outputs"].items():
                if oc.startswith("B1"):
                    for e in rec.get("B1 unmarked log(L/eps)", []):
                        st["2to1 orders"] |= orders(sp.sympify(e["coefficient"], locals=LOC))
                        st["2to1 fields"].add(" ".join(PAT.fullmatch(f).group(1) for f in e["fields"] if f != "eta"))
                    continue
                for e in rec.get("unmarked log(L/eps) A_O G0", []):
                    hasA = True
                    st["A orders"] |= orders(sp.sympify(e["coefficient"], locals=LOC))
                    st["A fields"].add(" ".join(PAT.fullmatch(f).group(1) for f in e["fields"] if f != "eta"))
                nB += bool(rec.get("unmarked 1/eps B_O G0"))
                nB2 += bool(rec.get("unmarked 1/eps^2 G0"))
            nA += hasA
        row = {"configs": len(d["configs"]), "configs with A_O != 0": nA, "A_O orders": sorted(st["A orders"]),
               "A_O output fields": sorted(st["A fields"]), "B_O nonzero outputs": nB, "1/eps^2 nonzero outputs": nB2,
               "2->1 orders": sorted(st["2to1 orders"]), "2->1 output fields": sorted(st["2to1 fields"])}
        res[f"{X},{Y}"] = row
        print(f"| ({X},{Y}) | {row['configs']} | {nA} | {', '.join(row['A_O orders'])} | {'; '.join(row['A_O output fields'][:6])}"
              f"{' ...' if len(row['A_O output fields']) > 6 else ''} | {nB} | {nB2} | {', '.join(row['2->1 orders'])} | "
              f"{'; '.join(row['2->1 output fields'][:4])} |")
    CE.dump(CE.OUT / "ao_table.json", res)


if __name__ == "__main__":
    main()
