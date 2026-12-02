#!/usr/bin/env python3
"""Ch3-2 (2)/(3): glueball pair frak f_A frak f_B at order g^4, channel (Lambda, V, V, V), emax 0 (pentagons, boxes
with a quartic vertex, curvature boxes, ...), off-shell reading, kappa contraction done in the analysis.
Also the Delta_0 double insertion in the same channel.  -> out/ff4_offshell.json"""
import sys, json, time
import lib36 as L
sys.path.insert(0, str(L.ROOT / "stage25"))
import run_s1 as RS  # noqa: E402
MD = L.MD
gg, g3, gh, g4, D0 = MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon(), L.mext.four_gluon(), MD.delta0()
ORD = [gg, g3, gh, g4]
if __name__ == "__main__":
    ops = RS.operators()
    E, O = ops["ff"]["E"], ops["ff"]["O"]
    ext4 = [("L", 0, "C"), ("V", 1, "D"), ("V", 2, "E"), ("V", 3, "G")]
    out = {"g4_LVVV": {}, "g4_LVVV_D0": {}}
    t0 = time.time()
    seqs = [s for s in L.sequences(ORD, 4) if sum(v.order for v in s) <= 4]
    print("n seqs", len(seqs), flush=True)
    for i, s in enumerate(seqs):
        r = L.run_family(E, [s], ext4, 4, 0)
        out["g4_LVVV"].update(r)
        if i % 20 == 0:
            print(i, round(time.time() - t0, 1), flush=True)
    seqsD = [s for s in L.sequences(ORD, 3, extra=D0) if sum(v.order for v in s) <= 4]
    out["g4_LVVV_D0"] = L.run_family(O, seqsD, ext4, 4, 0)
    print("D0 done", round(time.time() - t0, 1), flush=True)
    json.dump(out, open(L.OUT / "ff4_offshell.json", "w"), indent=0)
    print("done", round(time.time() - t0, 1), flush=True)
