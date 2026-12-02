#!/usr/bin/env python3
"""Ch3-2 (2): channel (c, V, V, Lambda^dd) of s_1(frak f_A frak f_B) at order g^4, O(xi^1), emax 0.
s_0 B_glue has ghost terms only up to three fields, so the kappa-contracted result must vanish.
-> out/cdd4_offshell.json"""
import sys, json, time
import lib36 as L
sys.path.insert(0, str(L.ROOT / "stage25"))
import run_s1 as RS  # noqa: E402
MD = L.MD
ORD = [MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon(), L.mext.four_gluon(), L.lambda_dd_vertex()]
if __name__ == "__main__":
    E = RS.operators()["ff"]["E"]
    t0 = time.time()
    e4 = [("c", 0, "E"), ("V", 1, "D"), ("V", 2, "H"), ("Ld", 3, "G")]
    seqs = [s for s in L.sequences(ORD, 4) if sum(v.order for v in s) <= 4]
    out = {"g4_cVVLd": {}}
    for i, s in enumerate(seqs):
        out["g4_cVVLd"].update(L.run_family(E, [s], e4, 4, 0))
        if i % 100 == 0:
            print(i, len(seqs), round(time.time() - t0, 1), flush=True)
    json.dump(out, open(L.OUT / "cdd4_offshell.json", "w"), indent=0)
    print("done", round(time.time() - t0, 1), flush=True)
