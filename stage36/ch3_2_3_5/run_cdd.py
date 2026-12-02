#!/usr/bin/env python3
"""Ch3-2 (2): ghost- and antifield-dependent outputs of s_1(frak f_A frak f_B) at O(xi^1):
channels (c, Lambda^dd) at g^2 (emax 2) and (c, V, Lambda^dd) at g^3 (emax 1), with the BRST antifield vertex
-g[c, Lambda].Lambda^dd added to the Stage 25 vertex set (lib36.lambda_dd_vertex).  These are the only O(xi^1)
channels in which s_0 B_glue has ghost-dependent terms (all are proportional to lambda^dd).
-> out/cdd_offshell.json"""
import sys, json, time
import lib36 as L
sys.path.insert(0, str(L.ROOT / "stage25"))
import run_s1 as RS  # noqa: E402
MD = L.MD
ORD = [MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon(), L.mext.four_gluon(), L.lambda_dd_vertex()]
D0 = MD.delta0()
if __name__ == "__main__":
    ops = RS.operators()
    E, O = ops["ff"]["E"], ops["ff"]["O"]
    t0 = time.time()
    out = {}
    e2 = [("c", 0, "E"), ("Ld", 1, "G")]
    out["g2_cLd"] = L.run_family(E, L.sequences(ORD, 2), e2, 2, 2)
    out["g2_cLd_D0"] = L.run_family(O, L.sequences(ORD, 1, extra=D0), e2, 2, 2)
    print("g2", round(time.time() - t0, 1), flush=True)
    e3 = [("c", 0, "E"), ("V", 1, "D"), ("Ld", 2, "G")]
    out["g3_cVLd"] = L.run_family(E, L.sequences(ORD, 3), e3, 3, 1)
    out["g3_cVLd_D0"] = L.run_family(O, L.sequences(ORD, 2, extra=D0), e3, 3, 1)
    print("g3", round(time.time() - t0, 1), flush=True)
    json.dump(out, open(L.OUT / "cdd_offshell.json", "w"), indent=0)
