#!/usr/bin/env python3
"""delta A_O = r(sigma) O + R for the pairs that mix: r fixed on the antifield/letter monomial of O, R displayed."""
import json, sys
import sympy as sp
import sigma_engine as SE
from sigma_engine import E, Exact, OUT, SIG
from op_sigma import OpModes, MODES
from analysis_sigma import parse

def run(X, dX, Y, dY):
    md = OpModes(MODES)
    S = md.S
    O = md.operator(X, dX, Y, dY, "p1", "p2")
    if S.parity(O) == 1:
        O = S.mul({(md.eta,): Exact.const(1)}, O)
    r = json.load(open(OUT / f"opsig_{X}{dX}_{Y}{dY}_matter.json"))
    res = {}
    for lab, z in (("W=0", {E.YSYM: 0, E.YBSYM: 0}), ("y", None)):
        A = parse(md, r["delta_A_O_log[all]"], part="any", zero=z)
        # least-structure choice: r from the monomial of O with the fewest momenta
        best = None
        for m, c in O.items():
            if m in A:
                q = sp.simplify(A[m].sym() / c.sym())
                if q.free_symbols <= {SIG, E.GSYM}:
                    best = q
                    break
        rr = best if best is not None else sp.Integer(0)
        R = S.clean(S.sub(A, S.scale(Exact.const(rr), O)))
        res[lab] = {"r": str(sp.factor(rr)).replace("unused", "sigma"), "R": SE.show(md, R)}
        print(X, dX, Y, dY, lab, "r =", res[lab]["r"])
        for e in res[lab]["R"]:
            print("    R:", e["fields"], sp.factor(sp.sympify(e["coefficient"].replace("sigma", "s"))))
    return res

if __name__ == "__main__":
    out = {}
    for t in sys.argv[1:]:
        X, dX, Y, dY = (t.split(":") + ["", "", "", ""])[:4]
        out[t] = run(X, dX, Y, dY)
    SE.dump(OUT / "decompose_logs.json", out)
