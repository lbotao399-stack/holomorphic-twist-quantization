#!/usr/bin/env python3
"""Stage 24: the change of s_1 between the standard and the split gauge, as an exact free-BRST term.

For each pair (output of q1_pairs.py), Delta = s_1^{G0}(O) - s_1^{GS}(O) on two external legs (rational and log(3/2)
parts separately).  Checks:
  (a) Q_lin Delta = 0  (Q_lin = the free differential M on the two external legs);
  (b) the class of Delta is zero:  (pi x pi) Delta = 0;
  (c) U_1 := h2 Delta with the two-leg tensor homotopy  h2 = 1/2 (h_1 + h_2 + Pi_1 h_2 + h_1 Pi_2)  (Stage 12/23)
      satisfies  Q_lin U_1 = Delta  exactly.
So s_1^{G0} = s_1^{GS} + Q_lin U_1 on the two-leg sector: the gauge change is the transport generator U_1 of (T1)
at this order, and all log(3/2) of the standard gauge sit in U_1.
Usage: python3 stage24/q1_transport.py [json files]   -> appends 'transport' to each json and prints a summary
"""
from pathlib import Path
import json, sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage24"))
import q1_pairs as QP
MC, Exact = QP.MC, QP.Exact

md = QP.PairModes()
S = md.S
NAMEIDX = {n: i for i, n in enumerate(MC.NAMES)}


def coord(field):
    if field == "eta":
        return md.eta
    name, mode = field[:-1].split("(")
    return md.idx[mode] * MC.NP + NAMEIDX[name]


def poly(entries):
    out = {}
    for e in entries:
        mono = tuple(coord(f) for f in e["fields"])
        c = Exact.const(sp.sympify(e["coefficient"], locals={"I": sp.I, "sqrt": sp.sqrt}))
        out = S.add(out, {mono: c})
    return out


def leg_map(key, modes, parity):
    return S.derivation(md.lifted(QP.DATA, key, modes)[0], parity)


Qext = leg_map("M", ["p1", "p2"], 1)
h1, h2 = leg_map("h", ["p1"], 1), leg_map("h", ["p2"], 1)
P1, P2 = leg_map("Pi", ["p1"], 0), leg_map("Pi", ["p2"], 0)
proj = QP.projector(md)


def H2(x):
    return S.scale(Exact.const(sp.Rational(1, 2)), S.add(S.add(h1(x), h2(x)), S.add(P1(h2(x)), h1(P2(x)))))


def analyse(path):
    r = json.load(open(path))
    out = {}
    for part in ("rational", "log(3/2)"):
        D = S.sub(poly(r["gauges"]["G0"]["raw"][part]), poly(r["gauges"]["GS"]["raw"][part]))
        U = S.clean(H2(D))
        out[part] = {"Delta terms": len(D),
                     "Q_lin Delta = 0": not S.clean(Qext(D)),
                     "class of Delta = 0": not S.clean(proj(D)),
                     "Q_lin U_1 = Delta": not S.sub(S.clean(Qext(U)), D),
                     "U_1": QP.show(md, U)}
    r["transport"] = out
    json.dump(r, open(path, "w"), indent=1)
    return {p: {k: v for k, v in o.items() if k != "U_1"} for p, o in out.items()}, out


if __name__ == "__main__":
    for p in sys.argv[1:]:
        s, full = analyse(p)
        print(Path(p).name, json.dumps(s))
        for part in full:
            for e in full[part]["U_1"][:12]:
                print("   ", part, e["fields"], e["coefficient"])
