#!/usr/bin/env python3
"""Ch3-2 discrepancy: MS-bar pole parts (npow 0, units 1/(16 pi^2 eps)) of the one-loop graphs of the operator
O = frak f_A frak f_B (frak f = (i/2) fhat) itself, channels (V,V) at g^2 (emax 2) and (V,V,V) at g^3 (emax 1),
read off shell (all V components and momenta).  -> out/ct_offshell.json"""
import sys, json, time
import lib36 as L
sys.path.insert(0, str(L.ROOT / "stage25"))
import run_s1 as RS  # noqa: E402
MD = L.MD
ORD = [MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon(), L.mext.four_gluon()]
if __name__ == "__main__":
    O = RS.operators()["ff"]["O"]
    t0 = time.time()
    out = {}
    out["g2_VV"] = L.run_family(O, L.sequences(ORD, 2), [("V", 0, "C"), ("V", 1, "D")], 2, 2)
    print("g2", round(time.time() - t0, 1), flush=True)
    out["g3_VVV"] = L.run_family(O, L.sequences(ORD, 3), [("V", 0, "C"), ("V", 1, "D"), ("V", 2, "E")], 3, 1)
    print("g3", round(time.time() - t0, 1), flush=True)
    json.dump(out, open(L.OUT / "ct_offshell.json", "w"), indent=0)
