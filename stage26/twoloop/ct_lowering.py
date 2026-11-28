#!/usr/bin/env python3
"""Stage 26 / two loops, input check: the one-loop letter-lowering maps (two letters -> one letter, order g) of every
pure-SYM two-letter subword, in BMHV DR (Stage 25 engine), on the BPS sector.

These are the only one-loop maps that lower the letter number.  Inserted into one-loop graphs they are the only
counterterm-type contributions that can feed the 3 -> 2 part of s_2 (README, selection rule (S3)).  The claim
checked here: every such map is an equation-of-motion operator, i.e. it vanishes on the BPS sector on shell
(lambdabar(p) = u p_+, external V through f_{++} with p holomorphic, ghost c(p) with p^2 = 0 automatically).
For each operator O = X^A Y^B and each single external field, the pole (n^0) and the finite part (-2 R_1) of
[O].Gamma^(1) at order g are evaluated off shell and on shell.
Writes stage26/twoloop/ct_lowering.json
"""
import json, sys
from pathlib import Path
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "stage25"))
import bmhv as B
import model as MD
import analyze as AN
import run_s1 as RS

ops = RS.operators()
EXT = [("L", [("L", 0, "C")]), ("V", [("V", 0, "C")]), ("c", [("c", 0, "C")]), ("cb", [("cb", 0, "C")])]
u = sp.Symbol("u")


def run(op):
    out = {}
    for fname, ext in EXT:
        eng = B.Engine(n_ext=1, emax=3)
        ring = B.Ring(MD.Model, eng)
        acc = {}
        for part, X, wd, x2 in (("O", ops[op]["O"], False, False), ("E", ops[op]["E"], False, False),
                                 ("Delta0", ops[op]["O"], True, False), ("O_xi2", ops[op]["O"], False, True),
                                 ("E_xi2", ops[op]["E"], False, True), ("Delta0_xi2", ops[op]["O"], True, True)):
            if not X.terms:
                continue
            for seq in RS.sequences(1, wd, x2):
                if sum(v.order for v in seq) > 1:
                    continue
                res = ring.run(X, seq, ext, order=1)
                for ck, d in res.items():
                    for ee, dd in d.items():
                        for npow, arr in dd.items():
                            k = (part, ck, ee, npow)
                            acc[k] = acc.get(k, 0) + arr
        rows = {}
        for (part, ck, ee, npow), arr in acc.items():
            arr = np.asarray(arr)
            if np.abs(arr).max() < 1e-12:
                continue
            shape = arr.shape
            val = AN.bps_poly(arr.reshape(-1) * (-2 if npow == 1 else 1), shape, ext, ee)
            key = f"{part} {ck} {'pole' if npow == 0 else 'finite'}"
            rows[key] = rows.get(key, 0) + val
        res = {}
        for key, val in rows.items():
            val = sp.expand(val)
            if val == 0:
                continue
            on = val
            if fname == "L":
                on = sp.expand(val.subs({AN.lb0[0]: u * AN.bp[0], AN.lb0[1]: u * AN.bp[1]}, simultaneous=True))
            if fname == "V":
                kappa, gauge, ok, rest = AN.gauge_to_f(val, 0)
                on = sp.expand(kappa * AN.fA) if (sp.expand(gauge) == 0 and ok and rest == 0) else val
            res[key] = dict(off_shell=str(sp.factor(val)), on_shell=str(sp.factor(on)), vanishes_on_shell=(on == 0))
        out[fname] = res
    return out


if __name__ == "__main__":
    names = sys.argv[1:] or ["ff", "flb0", "flb1", "lbf0", "lbf1", "fc", "cf", "fdc0", "fdc1", "dcf0", "dcf1",
                             "lblb00", "lblb01", "lblb10", "lblb11"]
    rep = {}
    for op in names:
        rep[op] = run(op)
        bad = [(f, k) for f, r in rep[op].items() for k, v in r.items() if not v["vanishes_on_shell"]]
        print(op, "single-letter outputs:", sum(len(r) for r in rep[op].values()),
              " all vanish on shell:" , not bad, "" if not bad else bad, flush=True)
    json.dump(rep, open(HERE / "ct_lowering.json", "w"), indent=1)
