#!/usr/bin/env python3
"""Direct ordinary vector-antifield and antighost loops, open relative b source."""
import argparse
import itertools as it
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import sympy as S

W = __import__("replay-open-derivative-g2-incoming-two-vector")
P, M, L = W.P, W.M, W.L


def wick(momenta, polarizations, colors, field):
    external = [("L", 0, "C"), (field, 1, "D")]
    src = W.coupled_source(0)
    cubic = L.v_dd_vertex() if field == "Vd" else M.ghost_gluon()
    raw = P.Raw(momenta, polarizations, colors)
    local = W.Local(momenta, polarizations, colors)
    orders = []
    for seq in it.permutations((cubic, M.gaugino_gluon(), M.mixing())):
        one = P.Raw(momenta, polarizations, colors)
        one.run(src, seq, external, order=2)
        active = False
        for route, row in one.rows.items():
            for k, value in row.items():
                raw.rows[route][k] += value
                active |= bool(value)
        if active:
            orders.append([v.name for v in seq])
        local.run(src, seq, external, order=2)
    assert len(orders) == 2, orders
    assert not local.pole and not local.hat_finite, (local.pole, local.hat_finite)
    return {(r,k): P.number(v) for r,row in raw.rows.items() for k,v in row.items() if v}, orders


def integrate(raw):
    by_route = defaultdict(list)
    for (r,k),v in raw.items():
        by_route[r].append((k,v))
    result = S.S.Zero
    for route, row in by_route.items():
        assert len(route) == 4 and len(set(route)) == 3
        alpha, beta = P.F.reduce(route, row)
        assert alpha == 0, (route, alpha)
        result += beta
    return S.expand(result)


def run():
    result = []
    q = np.array((1,0,2,1))
    v = np.array((1,0,0,0))
    # Original source order uses vector first. Switching the two exterior
    # slots in this replay puts the odd gluino first, as in the signed
    # antifield/antighost replacement identity.
    labels = (1,2,2,1)
    colors = dict(zip("ABCD", labels))
    for p in ((2,1,0,-1),(1,-1,1,3)):
        mom = (p,tuple(map(int,q)))
        for spin in (2,3):
            lam = np.eye(4,dtype=int)[spin]
            ghost, ghost_orders = wick(mom, (lam,), colors, "cb")
            along, antifield_orders = wick(mom, (lam,q), colors, "Vd")
            assert ghost and ghost.keys() == along.keys()
            sign = next(ghost[k]/along[k] for k in along)
            assert sign == S.I and all(S.expand(ghost[k] - S.I*along[k]) == 0 for k in along), sign
            euler, _ = wick(mom, (lam,-int(q@q)*v), colors, "Vd")
            sewn, _ = wick(mom, (lam,-int(q@q)*v+q*int(q@v)), colors, "Vd")
            keys = euler.keys() | ghost.keys() | sewn.keys()
            assert all(S.expand(sewn.get(k,0) - euler.get(k,0) + S.I*int(q@v)*ghost.get(k,0)) == 0 for k in keys)
            finite = integrate(sewn)
            assert S.expand(finite-integrate(euler)+S.I*int(q@v)*integrate(ghost))==0
            print(mom,spin,len(ghost),len(sewn),finite,flush=True)
            result.append({"momenta_lambda_then_vector":mom,
                "colors_inputs_lambda_vector":labels, "lambda_component":spin,
                "vector_polarization":v.tolist(), "ordered_antifield_cycles":antifield_orders,
                "ordered_antighost_cycles":ghost_orders,"partner_coefficients":len(ghost),
                "sewn_coefficients":len(sewn), "paired_pole_and_hat_finite":[0,0],
                "paired_ordinary_finite":str(finite)})
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("output", type=Path)
    a = ap.parse_args()
    a.output.write_text(json.dumps(run(),indent=2)+"\n")
