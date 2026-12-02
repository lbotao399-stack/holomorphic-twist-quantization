#!/usr/bin/env python3
"""Stage 36 / Ch3-4: order-g^3 graphs versus the covariant completion of the off-shell order-g^2 output.

For O_1 = phibar_A fhat_B (open colour) the order-g^2 local output (finite BMHV part, BPS sector, lambdabar off shell)
is  sum_n N_n(A,B,C,D) [ b_a P_n^a(lbar) + c_a Q_n^a(lbar) ]   (b: phibar momentum, c: lambdabar momentum).
Covariant completion (engine conventions nabla phibar = d phibar - g phibar V rho, nabla lbar = d lbar + g [V, lbar]):
    b_a -> i g V_a^E rho(E)_{C X} (old phibar index C -> X),    c_a -> -i g F_{X E D} V_a^E (old lbar index D -> X).
The order-g^3 output on (phibar_C, lbar_D, V_E) at zero momentum is compared with this prediction tensor by tensor for
su(3) 3+3bar+1, su(3) 3 (complex) and su(3) adjoint (real), and the non-covariant part (index-position violations) of the
summed order-g^3 output is reported.  Per-diagram values are given in units of the covariant prediction.
O_2 = phibar_A psihat^B: order g^2 output (lbar, lbar) carries no derivative, so its completion has no V term: the
order-g^3 (lbar, lbar, V) output must vanish (or be one-site / non-covariant), which is tested in the same way.
Usage: python3 g3analyze.py VARIANT OP"""
import itertools, json, pickle, sys
from collections import defaultdict
from pathlib import Path
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
import majmodel as MJ  # noqa
import gcompare as GC
import analyze as AN
import majcompare as MC

b1, b2 = AN.bp
c1, c2 = AN.cp
LB = AN.lb1            # lambdabar on leg 1
LB0 = AN.lb0           # lambdabar on leg 0 (O_2)
VV = sp.symbols("VE1 VE2")   # V_+ on leg 2 (stage35 pdiag renames analyze.V1 when mext is imported)


def factors(ck):
    """engine colour key -> list of (coefficient, (facs, dpairs)) with 'F' heads"""
    out = []
    for c0, facl in GC.from_engine_key(ck):
        facs = tuple(f for f in facl if f[0] != "d")
        dps = tuple(tuple(f[1:]) for f in facl if f[0] == "d")
        out.append((c0, (facs, dps)))
    return out


def tensor(net, R, free):
    facs, dps = net
    # dummies may be shared names like 'x0'; net_tensor handles any names
    return MC.net_tensor((facs, dps), R, free)


def poly_terms(expr, gens):
    expr = sp.expand(expr)
    if expr == 0:
        return {}
    return dict(sp.Poly(expr, *gens).terms())


def numeric(store, R, free, gens, labels=None):
    """{monomial: tensor over free} summed over labels"""
    acc = defaultdict(lambda: 0)
    for lab, d in store.items():
        if labels is not None and lab not in labels:
            continue
        for ck, e in d.items():
            terms = poly_terms(e, gens)
            if not terms:
                continue
            for c0, net in factors(ck):
                T = tensor(net, R, free) * complex(c0)
                for m, cf in terms.items():
                    acc[m] = acc[m] + complex(cf) * T
    return acc


def covariant_prediction_O1(store2, R):
    """g^3 prediction tensors over (A,B,C,D,E) from the g^2 output over (A,B,C,D)"""
    free2, free3 = ["A", "B", "C", "D"], ["A", "B", "C", "D", "E"]
    rho, F = R["rho"], R["F"]
    acc = defaultdict(lambda: 0)
    for lab, d in store2.items():
        for ck, e in d.items():
            e = sp.expand(e)
            for c0, net in factors(ck):
                T2 = tensor(net, R, free2) * complex(c0)           # [A,B,C,D]
                for a, (bs, cs) in enumerate(((b1, c1), (b2, c2))):
                    eb = sp.expand(sp.diff(e, bs))
                    ec = sp.expand(sp.diff(e, cs))
                    # b_a -> i V_a^E rho(E)_{C X} with T2[..., X, D]
                    if eb != 0:
                        T3 = 1j * np.einsum("abxd,ecx->abcde", T2, rho)
                        for m, cf in poly_terms(eb, LB).items():
                            acc[(m, a)] = acc[(m, a)] + complex(cf) * T3
                    # c_a -> -i F_{X E D} V_a^E with T2[..., C, X]
                    if ec != 0:
                        T3 = -1j * np.einsum("abcx,xed->abcde", T2, F)
                        for m, cf in poly_terms(ec, LB).items():
                            acc[(m, a)] = acc[(m, a)] + complex(cf) * T3
    return acc


def actual_O1(store3, R, labels=None):
    acc = numeric(store3, R, ["A", "B", "C", "D", "E"], list(LB) + list(VV), labels)
    out = defaultdict(lambda: 0)
    for m, T in acc.items():
        lbm, vm = m[:2], m[2:]
        assert sum(vm) == 1, m
        out[(lbm, vm.index(1))] = out[(lbm, vm.index(1))] + T
    return out


def compare(pred, act):
    keys = set(pred) | set(act)
    scale = max([float(np.abs(v).max()) for v in pred.values()] + [1e-300])
    diff = max([float(np.abs(pred.get(k, 0) - act.get(k, 0)).max()) for k in keys] + [0.0])
    # best scalar ratio act = r pred
    num = sum(np.vdot(np.ravel(pred[k]), np.ravel(act.get(k, 0 * pred[k]))) for k in pred)
    den = sum(np.vdot(np.ravel(pred[k]), np.ravel(pred[k])) for k in pred)
    r = num / den if abs(den) > 0 else 0
    res = max([float(np.abs(act.get(k, 0) - r * pred.get(k, 0)).max()) for k in keys] + [0.0])
    return dict(max_diff=diff, scale=scale, ratio=complex(r), residual_after_ratio=res)


def noncov_part(store3, R, X="phib:P", Y="f", legs=("PB", "L", "V")):
    """sum over labels of the g^3 output restricted to non-covariant networks (index positions), numerically"""
    lk = [0] * 8
    if legs[0] == "PB":
        lk[4] = 1
    sub = defaultdict(dict)
    for lab, d in store3.items():
        for ck, e in d.items():
            for c0, net in factors(ck):
                if MC.noncovariant((net[0], net[1]), X, Y, tuple(lk)):
                    sub[lab][ck] = e
    return sub


def main(variant, op):
    R_all = MC.reps()
    s2 = pickle.load(open(HERE / "out" / f"g3_{variant}_{op}_2.pkl", "rb"))["store"]
    s3 = pickle.load(open(HERE / "out" / f"g3_{variant}_{op}_3.pkl", "rb"))["store"]
    out = dict(g2_labels=sorted(s2), g3_labels=sorted(s3))
    if op == "O1":
        for rn, R in R_all.items():
            pred = covariant_prediction_O1(s2, R)
            act = actual_O1(s3, R)
            cmp_ = compare(pred, act)
            per = {}
            for lab in sorted(s3):
                a1 = actual_O1(s3, R, {lab})
                c = compare(pred, a1)
                per[lab] = [round(c["ratio"].real, 10), round(c["ratio"].imag, 10), c["residual_after_ratio"]]
            # non-covariant part of the summed g^3 output
            nc = noncov_part(s3, R)
            ncv = actual_O1(nc, R) if nc else {}
            ncmax = max([float(np.abs(v).max()) for v in ncv.values()] + [0.0])
            ncl = {}
            for lab in nc:
                a1 = actual_O1({lab: nc[lab]}, R)
                ncl[lab] = max([float(np.abs(v).max()) for v in a1.values()] + [0.0])
            out[rn] = dict(total=cmp_, per_diagram_ratio_to_covariant_completion=per,
                           noncovariant_total_max=ncmax, noncovariant_per_label_max=ncl)
            print(rn, "g^3 total vs covariant completion of g^2:", cmp_, " non-cov total", ncmax, flush=True)
    else:
        for rn, R in R_all.items():
            acc = numeric(s3, R, ["A", "B", "C", "D", "E"], list(LB0) + list(LB) + list(VV))
            mx = max([float(np.abs(v).max()) for v in acc.values()] + [0.0])
            per = {}
            for lab in sorted(s3):
                a1 = numeric(s3, R, ["A", "B", "C", "D", "E"], list(LB0) + list(LB) + list(VV), {lab})
                per[lab] = max([float(np.abs(v).max()) for v in a1.values()] + [0.0])
            out[rn] = dict(g3_total_max=mx, per_label_max=per)
            print(rn, "O2 g^3 (lbar, lbar, V) total max:", mx, flush=True)
    json.dump(out, open(HERE / "out" / f"g3analyze_{variant}_{op}.json", "w"), indent=1, default=str)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
