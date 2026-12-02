#!/usr/bin/env python3
"""Stage 34 / gauge_family: local primitive of the sigma-dependent bulk QME defect.

Reads out/bulksig_<theory>.json.  The sigma-dependent defect delta O_1^(2) is M-closed but its Pi-projection is not
zero (bulk_sigma.py check 'class Pi Pi = 0' fails): the projection is D_H-exact with a polynomial primitive
(holo_exact.py, Koszul homotopy).  Here, for each transcendental part: delta O_1 = M(delta F) with delta F local,
symmetrized under p -> -p as in stage31, and the cohomology class (must be 0) is reported.
Writes out/bulkpost_<theory>.json with delta_F_<part> (the change of the QME-restoring counterterm -F_1).
"""
import json, sys, time
import sympy as sp

import sigma_engine as SE
from sigma_engine import E, Exact, OUT, dump, show
import holo_exact as HX
from analysis_sigma import parse
from bulk_sigma import reflect


def run(theory="matter"):
    t0 = time.time()
    md = E.GenModes({"p1": (0, 1, 0), "k1": (1, 0, 0), "k1x": (1, 0, 0), "k2": (1, -1, 0), "k2x": (1, -1, 0)})
    S = md.S
    r = json.load(open(OUT / f"bulksig_{theory}.json"))
    hs = HX.HoloSolver(md, ["p1", "-p1"])
    res = {"theory": theory, "checks": {}}
    for cls_ in ("D", "I", "all"):
        for part, ent in r[f"delta_defect_finite[{cls_}]"].items():
            P = parse(md, ent, part="any")
            if not P:
                continue
            F, cls, ok = hs.primitive(P)
            Fs = S.clean(S.scale(Exact.const(sp.Rational(1, 2)), S.add(F, reflect(md, F))))
            okM = not S.clean(S.sub(hs.M(Fs), P))
            res["checks"][f"[{cls_}] {part}: class = 0"] = not cls
            res["checks"][f"[{cls_}] {part}: exact identity O = M F + iota*(class)"] = ok
            res["checks"][f"[{cls_}] {part}: M(delta F_sym) = delta O_1"] = okM
            if cls_ == "all":
                res[f"delta_F_{part}"] = show(md, Fs)
                res[f"delta_F_{part}_ghost_degrees"] = sorted({E.ghost_degree(md, m) for m in Fs})
    res["seconds"] = round(time.time() - t0, 1)
    print(json.dumps(res["checks"], indent=1))
    dump(OUT / f"bulkpost_{theory}.json", res)


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else "matter")
