"""Proper-time power counting of the fan integrands N_c (all 5 cuts): omega_S + |S| for every set S of propagator
lines (integrate_diag.power_counting).  < 0 for all S: no log(L/eps), no subtraction graph.  -> out/powercount_fan.json"""
import json
import fan_ref_common as FC
import integrate_diag as ID
res = {}
for cut in ["k0", "k1", "k2", "r1", "r2"]:
    pc = ID.power_counting(FC.Nc(cut), FC.U, FC.T, cut)
    res[cut] = pc
    print(cut, "max omega_S+|S| =", max(pc.values()), pc)
json.dump(res, open("out/powercount_fan.json", "w"), indent=1)
