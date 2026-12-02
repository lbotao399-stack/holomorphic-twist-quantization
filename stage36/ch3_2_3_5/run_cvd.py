#!/usr/bin/env python3
"""Ch3-2 (2): channel (c, V^dd, Lambda) of s_1(frak f_A frak f_B) at O(xi^1), order g^3, emax 0, with the BRST antifield
vertices g[V, c].V^dd and -g[c, Lambda].Lambda^dd added.  s_0 B_glue has no V^dd term, so the kappa-contracted
result must vanish (or B_glue needs a ghost term c V^dd ...).  -> out/cvd_offshell.json"""
import sys, json, time
import lib36 as L
sys.path.insert(0, str(L.ROOT / "stage25"))
import run_s1 as RS  # noqa: E402
MD = L.MD
ORD = [MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon(), L.mext.four_gluon(), L.lambda_dd_vertex(), L.v_dd_vertex()]
D0 = MD.delta0()
if __name__ == "__main__":
    ops = RS.operators()
    E, O = ops["ff"]["E"], ops["ff"]["O"]
    t0 = time.time()
    e3 = [("c", 0, "E"), ("Vd", 1, "D"), ("L", 2, "G")]
    out = {"g3_cVdL": L.run_family(E, L.sequences(ORD, 3), e3, 3, 0),
           "g3_cVdL_D0": L.run_family(O, L.sequences(ORD, 2, extra=D0), e3, 3, 0)}
    print("g3", round(time.time() - t0, 1), flush=True)
    json.dump(out, open(L.OUT / "cvd_offshell.json", "w"), indent=0)
