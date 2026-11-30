#!/usr/bin/env python3
"""Stage 31, two loops: words with holomorphic derivatives on the input letters.

(1) At the generic holomorphic scan point (scan.py), for the fan and the two bubble diagrams, every cut and both
    gauges: W(word with derivatives) = W(word) * prod_r prod_{a in dots_r} (i k_{r,+a}), entry by entry (the letter
    derivative is multiplicative in the engine, so the numerator keeps its form: the fan stays C N_c times the factor,
    the bubbles keep their vanishing factor).
(2) Off the plane (generic real momenta, q2_fan configuration 0): W(2p) = 2^(4+d) W(p), i.e. the integrand numerator
    is homogeneous of degree 4 + d, so on the plane the (2+.,2+.) part is the saddle value with no <q_+ q_-> pairing.
Usage: python3 deriv_check.py   -> out/deriv_check.json
"""
from pathlib import Path
from fractions import Fraction as Fr
import json, time
import sympy as sp
import graphs as GR
import scan as SC
import q2_fan as Q2F
import covd_check as CV

OUT = Path(__file__).resolve().parent / "out"
WORDS = [("b", "b", "b"), ("c", "b", "b"), ("g", "b", "be")]
PATTERNS = [("1", "", ""), ("", "2", ""), ("12", "", ""), ("1", "", "2")]
CUTS = {0: None, 1: ["L0", "L4"], 2: ["L2"]}


def plus(m):
    return [sp.expand(sum(GR.MC.SIG[mu][0, a] * GR.to_sym(m[mu]) for mu in range(4))) for a in range(2)]


def factor(gr, dots):
    f = sp.Integer(1)
    for j in range(3):
        k = gr.md.momS[gr.md.dart_mode[("O", f"X{j}")]]
        kp = [sp.expand(sum(GR.MC.SIG[mu][0, a] * k[mu] for mu in range(4))) for a in range(2)]
        for da in dots[j]:
            f *= sp.I * kp[int(da) - 1]
    return sp.expand(f)


def main():
    res = {"holomorphic point": {}, "off-plane degree": {}}
    for idx in (0, 1, 2):
        G, emb = GR.all_diagrams()[idx]
        pair = SC.free_names(G)
        gr = GR.Graph(G, emb, {pair[0]: SC.vec(*SC.KAP[0]), pair[1]: SC.vec(*SC.KAP[1])}, SC.vec(1, 0), SC.vec(0, 1), keys=("G0",))
        for word in WORDS:
            O0, _ = gr.operator(word)
            for cut in (CUTS[idx] or gr.labels):
                W0 = gr.cls(gr.amplitude(O0, cut, "G0"))
                for dots in PATTERNS:
                    t0 = time.time()
                    Od, _ = gr.operator(word, dots=dots)
                    Wd = gr.cls(gr.amplitude(Od, cut, "G0"))
                    fac = factor(gr, dots)
                    ok = set(Wd) == set(W0) and all(sp.expand(Wd[k] - W0[k] * fac) == 0 for k in W0)
                    res["holomorphic point"][f"d{idx} | {' '.join(word)} | {cut} | dots {dots}"] = {"W_d = W_0 * factor": ok, "W_0 non-zero": bool(W0)}
                    print(idx, word, cut, dots, ok, bool(W0), round(time.time() - t0, 1), "s", flush=True)
        json.dump(res, open(OUT / "deriv_check.json", "w"), indent=1)
    # off-plane degree, fan, tr(fff) and tr(phib f Psi), two patterns
    G, emb = GR.all_diagrams()[0]
    k0, k1, k2, p1 = Q2F.CONFIGS[0]
    p2 = tuple(-a + b + c + d for a, b, c, d in zip(p1, k0, k1, k2))
    grs = {}
    for s in (1, 2):
        sc = lambda v: tuple(Fr(s) * x for x in v)
        grs[s] = GR.Graph(G, emb, {"X0": sc(k0), "X1": sc(k1)}, sc(p1), sc(p2), keys=("G0",))
    for word in (("b", "b", "b"),):
        for dots in (("1", "", ""), ("12", "", ""), ("1", "", "2")):
            d = sum(len(x) for x in dots)
            for cut in grs[1].labels:
                W = {}
                for s in (1, 2):
                    O, _ = grs[s].operator(word, dots=dots)
                    W[s] = grs[s].cls(grs[s].amplitude(O, cut, "G0"))
                ok = set(W[1]) == set(W[2]) and all(sp.expand(W[2][k] - 2 ** (4 + d) * W[1][k]) == 0 for k in W[1])
                res["off-plane degree"][f"{' '.join(word)} | {cut} | dots {dots}"] = {f"W(2p) = 2^(4+{d}) W(p)": ok, "non-zero": bool(W[1])}
                print("off-plane", word, dots, cut, ok, flush=True)
                json.dump(res, open(OUT / "deriv_check.json", "w"), indent=1)
    res["all holomorphic-point checks"] = all(v["W_d = W_0 * factor"] for v in res["holomorphic point"].values())
    res["all off-plane degree checks"] = all(list(v.values())[0] for v in res["off-plane degree"].values())
    json.dump(res, open(OUT / "deriv_check.json", "w"), indent=1)
    print(res["all holomorphic-point checks"], res["all off-plane degree checks"])


if __name__ == "__main__":
    main()
