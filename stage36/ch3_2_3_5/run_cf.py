#!/usr/bin/env python3
"""Ch3-2 flag: the ghost--field-strength pair c^A frak f_B (frak f = (i/2) fhat), read off shell, per diagram.
  g2_Lc      (Lambda, c)      g^2, O(xi):   E insertion (-c E_f) and Delta_0 double insertion (odd: sign flipped)
  g2_LL_xi2  (Lambda, Lambda) g^2, O(xi^2): one O(xi) Feynman-gauge mixing vertex
  g3_LVc     (Lambda, V, c)   g^3, O(xi):   boxes (gaugino line, gluon line, ghost line), E and Delta_0 parts
-> out/cf_offshell.json"""
import sys, json, time
import lib36 as L
sys.path.insert(0, str(L.ROOT / "stage25"))
import run_s1 as RS  # noqa: E402
MD = L.MD
gg, g3, gh, g4, D0, MIX = MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon(), L.mext.four_gluon(), MD.delta0(), MD.mixing()
ORD = [gg, g3, gh, g4]
if __name__ == "__main__":
    ops = RS.operators()
    E, O = ops["cf"]["E"], ops["cf"]["O"]
    out = {}
    t0 = time.time()
    e2 = [("L", 0, "C"), ("c", 1, "E")]
    out["g2_Lc"] = L.run_family(E, L.sequences(ORD, 2), e2, 2, 1)
    out["g2_Lc_D0"] = L.run_family(O, L.sequences(ORD, 1, extra=D0), e2, 2, 1, sign=-1)
    eLL = [("L", 0, "C"), ("L", 1, "D")]
    out["g2_LL_xi2"] = L.run_family(E, L.sequences(ORD, 2, extra=MIX), eLL, 2, 2)
    out["g2_LL_xi2_D0"] = [None]
    seqs = [s[:q] + [D0] + s[q:] for s in L.sequences(ORD, 1, extra=MIX) for q in range(len(s) + 1)]
    out["g2_LL_xi2_D0"] = L.run_family(O, seqs, eLL, 2, 2, sign=-1)
    print("g2", round(time.time() - t0, 1), flush=True)
    e3 = [("L", 0, "C"), ("V", 1, "D"), ("c", 2, "E")]
    out["g3_LVc"] = L.run_family(E, L.sequences(ORD, 3), e3, 3, 0)
    out["g3_LVc_D0"] = L.run_family(O, L.sequences(ORD, 2, extra=D0), e3, 3, 0, sign=-1)
    print("g3", round(time.time() - t0, 1), flush=True)
    json.dump(out, open(L.OUT / "cf_offshell.json", "w"), indent=0)
