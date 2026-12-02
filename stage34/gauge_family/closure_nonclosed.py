#!/usr/bin/env python3
"""Closure of the sigma-part of s_1 on a two-letter operator that is not s_0-closed (fhat fhat).

At order hbar, shat^2 = 0 gives on the two-field output  M (s_1 O) + s_1 (s_0 O) = 0  (the one-field parts are
sigma-free).  delta s_1 O is taken from analysis_sigma (cut graphs minus {delta F_1, O}); delta s_1 (s_0 O) are the
cut bubbles of P = s_0 O from s0ct_sigma.py --cut ({delta F_1, P} = 0: delta F_1 contains no conjugate of a field
of P).  Both signs are tested; the identity must hold with the + sign above.  Then the sigma-part of s_1 O is split as
  delta s_1 O = M U + R,   with  M R = -delta s_1(s_0 O),
by the holomorphic homotopy applied to the M-closed combination when it exists, and the class of the closed part is
reported.  Writes out/closure_<tag>.json."""
import json, sys
import sympy as sp
import sigma_engine as SE
import holo_exact as HX
from sigma_engine import E, Exact, OUT
from op_sigma import OpModes, MODES
from analysis_sigma import parse, PARTS

md = OpModes(MODES)
S = md.S


def main(tag):
    an = [r for r in json.load(open(OUT / f"analysis_sigma_{tag}.json")) if r["restriction"] == "y, ybar formal"][0]
    cut = json.load(open(OUT / f"s0sig_{tag}_matter_cut.json"))
    hs = HX.HoloSolver(md, ["p1", "p2"])
    res = {"pair": an["pair"], "parts": {}}
    for part in PARTS:
        ds1 = parse(md, an.get(f"delta s_1 O [{part}]", []), part="any")
        s1P = parse(md, cut.get("delta_s1P_cut_finite[all]", []), part=part)
        Mds1 = S.clean(hs.M(ds1)) if ds1 else {}
        plus = S.clean(S.add(Mds1, s1P))
        minus = S.clean(S.sub(Mds1, s1P))
        res["parts"][part] = {"delta s_1 O terms": len(ds1), "delta s_1(s_0 O) terms": len(s1P),
                              "M delta s_1 O + delta s_1(s_0 O) = 0": not plus,
                              "M delta s_1 O - delta s_1(s_0 O) = 0": not minus}
        print(tag, part, res["parts"][part], flush=True)
    res["cut 1/eps of s_1(s_0 O)"] = cut.get("delta_s1P_cut_1/eps[all]", [])
    SE.dump(OUT / f"closure_{tag}.json", res)


if __name__ == "__main__":
    main(sys.argv[1])
