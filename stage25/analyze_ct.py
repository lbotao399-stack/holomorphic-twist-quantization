"""Poles of [O].Gamma^(1) on the BPS sector (units g^2/(16 pi^2 eps)); planar colour per N.
delta O_sing = - pole.  Gauge-invariant form via f; lambdabar kept off shell (the counterterm is an operator)."""
import json, sys
import sympy as sp
import analyze as AN

def load(op, ch):
    r = json.load(open(AN.OUT / f"ct_{op}_{ch}.json"))
    return r

def poles(op, ch):
    r = load(op, ch)
    ext = r["externals"]
    out = []
    for ck, ent in r["results"]["O"].items():
        ckt = json.loads(ck); ckt = (tuple(tuple(x) for x in ckt[0]), tuple(tuple(x) for x in ckt[1]))
        pole = 0
        for mono, d in ent.items():
            m = tuple(int(x) for x in mono.split())
            if "0" in d:
                data = d["0"]
                import numpy as np
                arr = np.array([complex(a, b) for a, b in data[:-1]])
                pole += AN.bps_poly(arr, data[-1], ext, m)
        pole = sp.expand(pole)
        e = pole
        for leg, (f, _, _) in enumerate(ext):
            if f == "V":
                kap, gauge, ok, rest = AN.gauge_to_f(e, leg)
                if not (gauge == 0 and ok and rest == 0):
                    out.append((ckt, None, "not gauge-invariant on BPS sector: " + str(sp.factor(e))))
                    break
                e = sp.expand(kap * (AN.fA if leg == 0 else AN.fB))
        else:
            aCD, aDC, a0, b0 = AN.planar_per_N(ckt)
            out.append((ckt, (aCD, aDC, a0, b0), sp.factor(e)))
    return out

if __name__ == "__main__":
    for op, ch in [("ff", "g2_VV"), ("flb0", "g2_VL"), ("flb0", "g1_L"), ("flb1", "g2_VL"), ("flb1", "g1_L")]:
        print(op, ch)
        for ck, pl, e in poles(op, ch):
            print("   ", ck, "planar (CD, DC, N^0):", pl, " pole on BPS:", e)
