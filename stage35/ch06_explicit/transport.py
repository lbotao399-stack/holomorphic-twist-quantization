#!/usr/bin/env python3
"""Stage 35: chain-level comparison of the two gauges for every pair.

For each pergraph output: raw totals R_std = sum of G0 graphs, R_split = sum of GS graphs (two output legs p1, p2,
all fields, exact, rational and log(3/2) parts).  Checks
  (1) M R_std = M R_split = 0       (M = free differential QBV + d_susy on the legs p1, p2);
  (2) pi(p1) pi(p2) (R_std - R_split) = 0  (equal classes);
  (3) R_std - R_split = M U with U = K(R_std - R_split), K the tensor homotopy of ol_engine (local, exact);
  (4) R_split - iota pi R_split: zero or M-exact (raw split output = holomorphic class up to an exact term).
Reports the field content of U, whether all log(3/2) terms of R_std sit in M U, and U itself.
Usage: python3 transport.py out/pg_*.json
"""
from pathlib import Path
import json, sys
import sympy as sp

import aggregate as A
import analyze_pairs as AP

E, QP, MC, Exact, MD = AP.E, AP.QP, AP.MC, AP.Exact, AP.MD
HERE = Path(__file__).resolve().parent


def totals(path):
    r, gs = A.load(path)
    S = MD.S
    out = {}
    for gauge in ("G0", "GS"):
        for part in ("rat", "log"):
            out[gauge, part] = {}
        for gr in gs:
            if gr["key"][0] != gauge:
                continue
            pp = AP.to_engine_poly(gr["terms"])
            for part in ("rat", "log"):
                out[gauge, part] = S.add(out[gauge, part], pp[part])
    return r, out


def fields_of(poly):
    return sorted({" ".join(MD.describe(m)) for m in poly})


def run(path):
    r, T = totals(path)
    S = MD.S
    M = E.free_derivation(MD, ["p1", "p2"])
    pi = E.pi_automorphism(MD, ["p1", "p2"])
    K = E.homotopy_K(MD, ["p1", "p2"])
    res = {"pair": r["pair"], "theory": r["theory"]}
    for part in ("rat", "log"):
        Rs, Rp = T["G0", part], T["GS", part]
        res[f"M R_std = 0 ({part})"] = not S.clean(M(Rs))
        res[f"M R_split = 0 ({part})"] = not S.clean(M(Rp))
        D = S.clean(S.sub(Rs, Rp))
        res[f"pi pi (R_std - R_split) = 0 ({part})"] = not S.clean(pi(D))
        U = S.clean(K(D))
        res[f"R_std - R_split = M U ({part})"] = not S.clean(S.sub(M(U), D))
        res[f"U fields ({part})"] = fields_of(U)
        res[f"U ({part})"] = [{"fields": MD.describe(m), "coefficient": str(sp.factor(c.sym()))} for m, c in U.items()]
        # raw split vs its class: R_split - iota pi R_split is M-exact (pi automorphism maps to iota-representatives)
        Dp = S.clean(S.sub(Rp, pi(Rp)))
        Up = S.clean(K(Dp))
        res[f"R_split - iota pi R_split ({part}) zero"] = not Dp
        res[f"R_split - iota pi R_split = M U' ({part})"] = not S.clean(S.sub(M(Up), Dp))
        res[f"U' fields ({part})"] = fields_of(Up)
    res["R_std has log(3/2)"] = bool(T["G0", "log"])
    res["R_split has log(3/2)"] = bool(T["GS", "log"])
    return res


if __name__ == "__main__":
    allres = []
    for p in sys.argv[1:]:
        res = run(p)
        allres.append(res)
        print("==", res["pair"], {k: v for k, v in res.items() if not k.startswith("U") and "fields" not in k and k != "pair"})
        print("   U fields rat:", res["U fields (rat)"], " log:", res["U fields (log)"], " U' fields:", res["U' fields (rat)"], res["U' fields (log)"])
    (HERE / "out" / "transport.json").write_text(json.dumps(allres, indent=1) + "\n")
