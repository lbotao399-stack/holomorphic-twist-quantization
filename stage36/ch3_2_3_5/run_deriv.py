#!/usr/bin/env python3
"""Ch3-3: order-g^2 two-site s_1 of  d_+^{I} frak f_A  d_+^{J} frak f_B  (channel (Lambda, V)) and of
d_+^{I} c^A  d_+^{J} frak f_B (channels (Lambda, c) at O(xi) and (Lambda, Lambda) at O(xi^2)), at GENERAL off-shell
four-dimensional momenta: every external momentum keeps its p_{-adot} components, every V its V_{-adot}, every
Lambda its lambda_a.  Derivative patterns up to total order 3.  -> out/deriv_offshell.json"""
import sys, json, time, itertools
import lib36 as L
sys.path.insert(0, str(L.ROOT / "stage25"))
import run_s1 as RS  # noqa: E402
P, MD, B = L.P, L.MD, L.B
gg, g3, gh, D0, MIX = MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon(), MD.delta0(), MD.mixing()
ORD = [gg, g3, gh]


def E_ff(dA, dB):
    fA = [P.deriv(t, dA) for t in P.lin(MD.f_part("A"))]
    fB = [P.deriv(t, dB) for t in P.lin(MD.f_part("B"))]
    eA = [P.deriv(t, dA) for t in P.lin(MD.E_f("A"))]
    eB = [P.deriv(t, dB) for t in P.lin(MD.E_f("B"))]
    v1 = MD.product(eA, fB, "x"); v2 = MD.product(fA, eB, "y")
    return B.Vertex("E", v1.terms + v2.terms, 0)


def ops_cf(dA, dB):
    cA = [P.deriv(t, dA) for t in MD.ghost_c("A")] if dA else MD.ghost_c("A")
    eB = [P.deriv(t, dB) for t in P.lin(MD.E_f("B"))]
    fB = [P.deriv(t, dB) for t in P.lin(MD.f_part("B"))]
    return MD.scaled(MD.product(cA, eB, "E"), -1), MD.product(cA, fB, "O")


PATS = [((), ()), ((0,), ()), ((1,), ()), ((), (0,)), ((), (1,)), ((0,), (1,)), ((1,), (0,)), ((0,), (0,)),
        ((0, 1), ()), ((), (0, 1)), ((0, 0), (1,)), ((0,), (0, 1))]
if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--patterns", type=int, default=len(PATS), choices=range(1, len(PATS)+1))
    args = parser.parse_args()
    out = {"ff": {}, "cf_Lc": {}, "cf_LL": {}}
    t0 = time.time()
    for dA, dB in PATS[:args.patterns]:
        m = len(dA) + len(dB)
        X = E_ff(dA, dB)
        out["ff"][str((dA, dB))] = L.run_family(X, L.sequences(ORD, 2), [("L", 0, "C"), ("V", 1, "D")], 2, 2 + m)
        E, O = ops_cf(dA, dB)
        r = L.run_family(E, L.sequences(ORD, 2), [("L", 0, "C"), ("c", 1, "E")], 2, 1 + m)
        r.update({"D0|" + k: v for k, v in L.run_family(O, L.sequences(ORD, 1, extra=D0), [("L", 0, "C"), ("c", 1, "E")], 2, 1 + m, sign=-1).items()})
        out["cf_Lc"][str((dA, dB))] = r
        r = L.run_family(E, L.sequences(ORD, 2, extra=MIX), [("L", 0, "C"), ("L", 1, "D")], 2, m)
        seqs = [s[:q] + [D0] + s[q:] for s in L.sequences(ORD, 1, extra=MIX) for q in range(len(s) + 1)]
        r.update({"D0|" + k: v for k, v in L.run_family(O, seqs, [("L", 0, "C"), ("L", 1, "D")], 2, m, sign=-1).items()})
        out["cf_LL"][str((dA, dB))] = r
        print((dA, dB), round(time.time() - t0, 1), flush=True)
        json.dump(out, open(L.OUT / "deriv_offshell.json", "w"), indent=0)
    print("done", round(time.time() - t0, 1), flush=True)
