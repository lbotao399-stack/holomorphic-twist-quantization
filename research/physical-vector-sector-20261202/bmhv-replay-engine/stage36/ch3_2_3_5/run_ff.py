#!/usr/bin/env python3
"""Ch3-2: per-diagram one-loop BMHV s_1 of the open-index pair  frak f_A frak f_B  (frak f = (i/2) fhat), read OFF SHELL.
Channels:  g2_LV   (Lambda, V)     order g^2, emax 2, insertion E_ff = E_f f + f E_f
           g3_LVV  (Lambda, V, V)  order g^3, emax 1, insertion E_ff
           g3_LVV_D0               order g^3, emax 1, double insertion Delta_0 (x) f f
Vertices: gaugino-gluon, three-gluon, ghost-gluon, quartic gluon (stage35 mext).
-> out/ff_offshell.json  {channel: {diagram label: {colour key: {fin, pole}}}}   (units 1/(16 pi^2), g = 1)"""
import sys, json, time
import lib36 as L
sys.path.insert(0, str(L.ROOT / "stage25"))
import run_s1 as RS  # noqa: E402

MD, B = L.MD, L.B
gg, g3, gh, g4, D0 = MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon(), L.mext.four_gluon(), MD.delta0()
ORD = [gg, g3, gh, g4]

if __name__ == "__main__":
    ops = RS.operators()
    E, O = ops["ff"]["E"], ops["ff"]["O"]
    out = {}
    t0 = time.time()
    ext2 = [("L", 0, "C"), ("V", 1, "D")]
    out["g2_LV"] = L.run_family(E, L.sequences(ORD, 2), ext2, 2, 2)
    print("g2", round(time.time() - t0, 1), flush=True)
    ext3 = [("L", 0, "C"), ("V", 1, "D"), ("V", 2, "E")]
    out["g3_LVV"] = L.run_family(E, L.sequences(ORD, 3), ext3, 3, 1)
    print("g3", round(time.time() - t0, 1), flush=True)
    out["g3_LVV_D0"] = L.run_family(O, L.sequences(ORD, 2, extra=D0), ext3, 3, 1)
    print("g3 D0", round(time.time() - t0, 1), flush=True)
    json.dump(out, open(L.OUT / "ff_offshell.json", "w"), indent=0)
    print("done", round(time.time() - t0, 1))

