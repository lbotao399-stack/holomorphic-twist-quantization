#!/usr/bin/env python3
"""The sigma-dependent logarithms of the operator counterterm, per pair (gap 4, sigma part).

For each pair, delta A_O(sigma) (coefficient of log(eps); O^CT_1 = A_O log(eps), i.e. of log(eps mu^2)) is compared
with the tree operator O itself: if delta A_O = r(sigma) O the pair renormalizes multiplicatively and r is reported;
otherwise the mixing is listed.  Units g^2/16pi^2 (y, ybar where present), gl(2) adjoint benchmark, traced operator.
Group factors: every sigma-dependent graph contains a gauge line between the two letter lines (classes D and I of
op_sigma.py), so its colour factor is the exchange tensor sum_A T_A^(X) T_A^(Y) of the two letters; on a
gauge-invariant pair it equals -C_2 of the letters' representation, and the gl(2) adjoint value -C_2 = -4 converts
the gl(2) number n into the general coefficient n/4 * C_2 (C_2(R) for matter letters, C_2(adj) for c, fhat).
The colour-split runs (opsig_*_k2vector / _k2chiral, _Q...) confirm the class of the internal line.
"""
import json, sys
from pathlib import Path
import sympy as sp

import sigma_engine as SE
from sigma_engine import E, Exact, OUT, SIG
from op_sigma import OpModes, MODES
from analysis_sigma import parse, PAIRS, EXTRA

SIGMA = sp.Symbol("sigma")


def ratio(md, A, O):
    """A = r O ?  returns r (sympy) or None"""
    S = md.S
    if not A:
        return sp.Integer(0)
    r = None
    for m, c in O.items():
        a = A.get(m)
        if a is None:
            return None
        q = sp.simplify(a.sym() / c.sym())
        if r is None:
            r = q
        elif sp.simplify(q - r) != 0:
            return None
    if set(A) - set(O):
        return None
    return sp.factor(r.subs(SIG, SIGMA))


def main():
    rows = []
    jobs = [(X, dX, Y, dY, "matter", "") for X, dX, Y, dY in PAIRS] + \
           [(X, dX, Y, dY, th, "") for X, dX, Y, dY, th in EXTRA] + \
           [(X, dX, Y, dY, "matter", "_u2fund") for X, dX, Y, dY in PAIRS]
    for X, dX, Y, dY, th, suffix in jobs:
        tag = f"{X}{dX}_{Y}{dY}_{th}{suffix}"
        p = OUT / f"opsig_{tag}.json"
        if not p.exists():
            continue
        r = json.load(open(p))
        md = OpModes(MODES)
        S = md.S
        O = md.operator(X, dX, Y, dY, "p1", "p2")
        if S.parity(O) == 1:
            O = S.mul({(md.eta,): Exact.const(1)}, O)
        row = {"pair": [X, dX, Y, dY], "theory": th, "rep": suffix[1:] or "adjoint"}
        for lab, zero in (("W=Wbar=0", {E.YSYM: 0, E.YBSYM: 0}), ("y, ybar", None)):
            A = parse(md, r["delta_A_O_log[all]"], part="any", zero=zero)
            rr = ratio(md, A, O)
            row[lab] = {"multiplicative": rr is not None, "r(sigma)": str(rr) if rr is not None else None,
                        "terms": SE.show(md, A)}
            A2 = parse(md, r["2to1_delta_A_O_log[all]"], part="any", zero=zero)
            row[lab]["2to1 log"] = SE.show(md, A2)
        rows.append(row)
        print(row["pair"], {k: (v["r(sigma)"] if v["multiplicative"] else f"mixing {len(v['terms'])} terms")
                            for k, v in row.items() if k not in ("pair", "theory", "rep")})
    SE.dump(OUT / "logs_table.json", rows)


if __name__ == "__main__":
    main()
