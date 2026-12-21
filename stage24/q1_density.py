#!/usr/bin/env python3
"""Stage 24: the two-site density of s_1 (adjacent letters X Y inside a longer single-trace word), from the manuscript
action, both gauges.

Operator  tr(X Y Z)  with a spectator letter Z (default bar_phi) that is not contracted; single attachment: X on e1
(mode k1), Y on e3 (mode -k3), Z at mode p0.  Colour: gl(3) matrix units with fixed outer indices
   X_{0b} Y_{b2} Z_{20},   outputs E_{01}(p1) E'_{12}(p2) Z_{20}(p0),
and the triangle's inner face index b summed over {0,1,2}; internal line k2 colours summed.  The planar density per
unit N is the contribution of one value of b; the script records the class for each b separately (they must agree
for a planar density) and their sum.
Usage: python3 stage24/q1_density.py X Y [dX] [dY] [Z]   -> stage24/out/dens_<X><dX>_<Y><dY>.json
"""
from pathlib import Path
import itertools, json, sys, time
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage24"))
import q1_pairs as QP
MK, MC, Exact = QP.MK, QP.MC, QP.Exact
OUT = ROOT / "stage24" / "out"


def run(X, Y, dX="", dY="", Z="g", keys=("G0", "GS")):
    t0 = time.time()
    md = QP.PairModes()
    S = md.S
    edges = {e: MC.edge_space(md, e) for e in (1, 2, 3)}
    DG = {key: {e: S.derivation(md.lifted(QP.DATA, key, [f"k{e}", f"-k{e}"])[0], 1) for e in (1, 2, 3)} for key in keys}
    for key in keys:
        DG[key]['gauge'] = key
    O = S.mul(S.mul(md.letter(X, "k1", dX), md.letter(Y, "-k3", dY)), md.letter(Z, "p0", ""))
    odd = S.parity(O) == 1
    if odd:
        O = S.mul({(md.eta,): Exact.const(1)}, O)
    total = {(key, b, m): {} for key in keys for b in range(3) for m in (1, 2, 3)}
    for b in range(3):
        for c, d in itertools.product(range(3), repeat=2):
            md.colour.update({"k1": (0, b), "-k1": (b, 0), "k3": (2, b), "-k3": (b, 2), "k2": (c, d), "-k2": (d, c),
                              "p1": (0, 1), "-p1": (1, 0), "p2": (1, 2), "-p2": (2, 1), "p0": (2, 0), "-p0": (0, 2)})
            I1, I2 = md.vertex(["-k1", "k2", "p1"]), md.vertex(["-k2", "k3", "p2"])
            for key in keys:
                for m, poly in MK.triangle(md, edges, DG[key], O, I1, I2).items():
                    total[key, b, m] = S.add(total[key, b, m], poly)
    table = MK.IntegralTable()
    proj = QP.projector(md)
    res = {"pair": [X, dX, Y, dY], "spectator": Z, "odd_source_eta": odd, "gauges": {}}
    for key in keys:
        res["gauges"][key] = {}
        for b in range(3):
            rats, logs, pows = {}, {}, {}
            for m in (1, 2, 3):
                for mono, coef in total[key, b, m].items():
                    r, l = table.integrate(coef, m)
                    rats[mono] = rats.get(mono, Exact()) + r
                    logs[mono] = logs.get(mono, Exact()) + l
                    pows[mono] = pows.get(mono, Exact()) + table.integrate_divergence(coef, m)
            rats, logs, pows = S.clean(rats), S.clean(logs), S.clean(pows)
            res["gauges"][key][f"b={b}"] = {
                "raw": {"rational": QP.show(md, rats), "log(3/2)": QP.show(md, logs), "1/eps": QP.show(md, pows)},
                "class": {"rational": QP.show(md, S.clean(proj(rats))), "log(3/2)": QP.show(md, S.clean(proj(logs)))}}
    res["seconds"] = round(time.time() - t0, 1)
    return res


if __name__ == "__main__":
    X, Y = sys.argv[1], sys.argv[2]
    dX = sys.argv[3] if len(sys.argv) > 3 else ""
    dY = sys.argv[4] if len(sys.argv) > 4 else ""
    Z = sys.argv[5] if len(sys.argv) > 5 else "g"
    name = OUT / f"dens_{X}{dX}_{Y}{dY}.json"
    r = run(X, Y, dX, dY, Z)
    json.dump(r, open(name, "w"), indent=1)
    print(name.name, r["seconds"])
    for key, g in r["gauges"].items():
        for b, v in g.items():
            print(key, b, json.dumps(v["class"])[:700])
