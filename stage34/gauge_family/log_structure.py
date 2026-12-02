#!/usr/bin/env python3
"""Basis-free structure of the sigma-dependent logarithm of O^CT on each pair:
   delta A_O = r(sigma) O + R,   r fixed on the monomials of O (least squares over Q(sigma) is not needed: r is read
   off one monomial and checked on all), and R classified by the free differential:
     M R = 0 and class(R) = 0  -> R = M(Y), an s_0-exact mixing (Y local, given);
     M R = 0 and class(R) != 0 -> R mixes into a nontrivial class (reported);
     M R != 0                  -> reported (the lock then involves {A_S, O} and A_P).
Engine normalization; writes out/log_structure.json."""
import json, sys
import sympy as sp

import sigma_engine as SE
from sigma_engine import E, Exact, OUT, SIG
from op_sigma import OpModes, MODES
from analysis_sigma import parse, PAIRS
import holo_exact as HX

md = OpModes(MODES)
S = md.S


def run(X, dX, Y, dY, theory="matter"):
    t = f"{X}{dX}_{Y}{dY}"
    O = md.operator(X, dX, Y, dY, "p1", "p2")
    if S.parity(O) == 1:
        O = S.mul({(md.eta,): Exact.const(1)}, O)
    r = json.load(open(OUT / f"opsig_{t}_{theory}.json"))
    hs = HX.HoloSolver(md, ["p1", "p2"])
    out = {}
    for lab, z in (("W=0", {E.YSYM: 0, E.YBSYM: 0}), ("y,ybar", None)):
        A = parse(md, r["delta_A_O_log[all]"], part="any", zero=z)
        if not A:
            out[lab] = {"delta A_O": 0}
            continue
        # r from the monomial of O whose ratio is momentum-free; check consistency on all monomials of O
        cands = []
        for m, c in O.items():
            q = sp.cancel(A[m].sym() / c.sym()) if m in A else sp.Integer(0)
            cands.append(q)
        rr = next((q for q in cands if not (q.free_symbols & set(E.BSYM + E.CSYM))), sp.Integer(0))
        R = S.clean(S.sub(A, S.scale(Exact.const(rr), O)))
        MR = S.clean(hs.M(R))
        d = {"r(sigma) (gl(2), units g^2/16pi^2)": str(sp.factor(rr)).replace("unused", "sigma"),
             "R terms": len(R), "M R = 0": not MR}
        if R and not MR:
            Yp, cls, ok = hs.primitive(R)
            d["class(R) = 0"] = not cls
            d["exact identity"] = ok
            d["class(R)"] = SE.show(md, cls)
            d["R"] = SE.show(md, R)
            if not cls:
                d["R = M(Y), Y"] = SE.show(md, Yp)
        elif R:
            d["R"] = SE.show(md, R)
            d["M R"] = SE.show(md, MR)
        # invariant form: when delta A_O is M-closed, compare its class with the class of O
        MA = S.clean(hs.M(A))
        d["M delta A_O = 0"] = not MA
        if not MA:
            _, cA, okA = hs.primitive(A)
            _, cO, okO = hs.primitive(O)
            rho = None
            if cO:
                m0 = next(iter(cO))
                rho = sp.cancel(cA.get(m0, Exact()).sym() / cO[m0].sym()) if cA else sp.Integer(0)
                if S.clean(S.sub(cA, S.scale(Exact.const(rho), cO))):
                    rho = None
            d["class(O) != 0"] = bool(cO)
            d["class(delta A_O) = rho class(O)"] = (str(sp.factor(rho)).replace("unused", "sigma") if rho is not None
                                                    else ("class(delta A_O) = 0" if not cA else "not proportional"))
        out[lab] = d
        print(t, lab, {k: v for k, v in d.items() if not isinstance(v, list)}, flush=True)
    return out


if __name__ == "__main__":
    want = sys.argv[1:]
    res = {}
    p = OUT / "log_structure.json"
    if p.exists():
        res = json.load(open(p))
    for X, dX, Y, dY in PAIRS:
        t = f"{X}{dX}_{Y}{dY}"
        if want and t not in want:
            continue
        if (OUT / f"opsig_{t}_matter.json").exists():
            res[t] = run(X, dX, Y, dY)
    SE.dump(p, res)
