#!/usr/bin/env python3
"""Stage 34 / complex_rep: chain-level dependence of s_1 on the chiral superpotential W (coupling y) and its
exactness.  For every kernel file and configuration, split the raw cut-triangle output (rational and log(3/2), G0 and
GS) into its y-dependent part Delta_y (all terms with a factor y; y enters at most linearly at order g y and y ybar)
and check:
  (a) Q_lin Delta_y = 0  (Q_lin = free differential on the two output legs),
  (b) (pi x pi) Delta_y = 0  (no class: W drops out of d_1),
  (c) Delta_y = Q_lin U_y with U_y = h2 Delta_y  (two-leg tensor homotopy of stage24/q1_transport.py),
and record the orders (g y, y ybar, ...) and the field content of Delta_y and of U_y.
Usage: python3 wdep.py [kernel json files] -> out/wdep.json
"""
import glob, json, sys
from pathlib import Path
import sympy as sp

import cr_engine as CE

sys.path.insert(0, str(CE.ROOT / "stage24"))
import q1_transport as QT  # noqa: E402

E = CE.E
y, yb, g = E.YSYM, E.YBSYM, E.GSYM
LOC = {"I": sp.I, "sqrt": sp.sqrt}
for s_ in E.BASE:
    LOC[str(s_)] = s_


def ypart(entries):
    out = []
    orders = set()
    for e in entries:
        c = sp.expand(sp.sympify(e["coefficient"], locals=LOC))
        cy = sp.expand(c - c.subs(y, 0))
        if cy != 0:
            out.append({"fields": e["fields"], "coefficient": str(cy)})
            for t in sp.Add.make_args(cy):
                orders.add(str(sp.Mul(*[f**k for f, k in t.as_powers_dict().items() if f in (g, y, yb)])))
    return out, orders


def main(files):
    rep = {}
    tot = {"configs with y in raw": 0, "Q_lin Delta_y = 0": 0, "class Delta_y = 0": 0, "Q_lin U_y = Delta_y": 0}
    for f in files:
        d = json.load(open(f))
        name = Path(f).name
        rows = {}
        for key, conf in d["configs"].items():
            for oc, rec in conf["outputs"].items():
                if oc.startswith("B1"):
                    continue
                for k in ("G0", "GS"):
                    for part in ("rational", "log(3/2)"):
                        ent = rec.get(f"T raw {part} {k}", [])
                        yp, orders = ypart(ent)
                        if not yp:
                            continue
                        D = QT.poly(yp)
                        U = QT.S.clean(QT.H2(D))
                        r = {"orders": sorted(orders), "Delta_y terms": len(D),
                             "Q_lin Delta_y = 0": not QT.S.clean(QT.Qext(D)),
                             "class Delta_y = 0": not QT.S.clean(QT.proj(D)),
                             "Q_lin U_y = Delta_y": not QT.S.sub(QT.S.clean(QT.Qext(U)), D),
                             "Delta_y": yp, "U_y": QT.QP.show(QT.md, U)}
                        rows[f"{key} -> {oc} {k} {part}"] = r
                        tot["configs with y in raw"] += 1
                        for c in ("Q_lin Delta_y = 0", "class Delta_y = 0", "Q_lin U_y = Delta_y"):
                            tot[c] += r[c]
        rep[name] = rows
        print(name, len(rows), flush=True)
    rep["totals"] = tot
    CE.dump(CE.OUT / "wdep.json", rep)
    print(json.dumps(tot))


if __name__ == "__main__":
    main(sys.argv[1:] or sorted(glob.glob(str(CE.OUT / "kern_*.json"))))
