#!/usr/bin/env python3
"""Stage 31: the classical master equation at quartic order fixes the quartic vertices of graphs.py.

    Q S_4 + (1/2) {S_3, S_3}_0 = 0     on four external modes a, b, c, d (one field per mode, colours of tr(abcd)),

with Q the free differential (derivation by the manuscript matrix M, Q = {S_free, -}), {,}_0 the contact antibracket
(MC.physical_heat on an internal mode m = -(a+b), resp. -(b+c): the two planar channels; (1/2) cancels the two
orders), S_3 = all cubic vertices (gauge-fixed, as in q2_fan), S_4 the quartic vertices of graphs.GraphModes.quartic.
Generic rational momenta.  Writes out/cme_quartic.json.
"""
from pathlib import Path
from fractions import Fraction as Fr
import json, sys, time
import sympy as sp
import graphs as GR

QP, MC, Exact, NP, NF = GR.QP, GR.MC, GR.Exact, GR.NP, GR.NF
OUT = Path(__file__).resolve().parent / "out"


class CMEModes(GR.GraphModes):
    def __init__(self, moms, cols):
        positive = list(moms)
        self.modes = positive + ["-" + m for m in positive]
        self.idx = {m: i for i, m in enumerate(self.modes)}
        self.mom, self.momS, self.colour, self.negof = {}, {}, {}, {}
        for m in positive:
            for name, v, cl in ((m, moms[m], cols[m]), ("-" + m, GR.neg4(moms[m]), cols[m][::-1])):
                self.mom[name] = tuple(GR.to_ring(x) for x in v)
                self.momS[name] = tuple(GR.to_sym(x) for x in v)
                self.colour[name] = cl
            self.negof[m], self.negof["-" + m] = "-" + m, m
        pairs = [(self.idx[m] * NP + f, self.idx[self.negof[m]] * NP + NF + f) for m in self.modes for f in range(NF)]
        self.eta = len(self.modes) * NP
        self.S = MC.Space(MC.PARITY * len(self.modes) + [1], pairs)
        self.active = list(self.modes)


def main():
    t0 = time.time()
    a = (Fr(3, 7), Fr(-2, 5), Fr(1, 3), Fr(5, 11))
    b = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7))
    c = (Fr(2, 3), Fr(-1, 4), Fr(3, 5), Fr(1, 7))
    d = tuple(-x - y - z for x, y, z in zip(a, b, c))
    moms = {"a": a, "b": b, "c": c, "d": d, "m1": GR.neg4(GR.add4(a, b)), "m2": GR.neg4(GR.add4(b, c))}
    cols = {"a": (0, 1), "b": (1, 2), "c": (2, 3), "d": (3, 0), "m1": (2, 0), "m2": (3, 1)}
    md = CMEModes(moms, cols)
    S = md.S
    S4 = md.quartic(["a", "b", "c", "d"])
    M = S.derivation(md.lifted(QP.DATA, "M", ["a", "b", "c", "d"])[0], 1)
    R1 = S.clean(M(S4))
    R2 = {}
    for (x, y, m), (z, w) in ((("a", "b", "m1"), ("c", "d")), (("b", "c", "m2"), ("d", "a"))):
        V1 = md.vertex([x, y, m])
        V2 = md.vertex(["-" + m, z, w])
        E = MC.Space(S.par, [(f, g) for f, g in S.pairs if f // NP in (md.idx[m], md.idx["-" + m])])
        R2 = S.add(R2, MC.physical_heat(md, E, V1, V2))
    R2 = S.clean(R2)
    plus = S.clean(S.add(R1, R2))
    minus = S.clean(S.sub(R1, R2))
    res = {"Q S4 monomials": len(R1), "{S3,S3}/2 monomials": len(R2), "S4 monomials": len(S4),
           "Q S4 + {S3,S3}/2 = 0": not plus, "Q S4 - {S3,S3}/2 = 0": not minus,
           "residual (first 10)": [{"fields": md.describe(mm), "coefficient": str(cc)} for mm, cc in list(plus.items())[:10]],
           "seconds": round(time.time() - t0)}
    # control: without S4 the equation fails (the quartic vertex is needed)
    res["control: {S3,S3}/2 alone nonzero"] = bool(R2)
    OUT.mkdir(exist_ok=True)
    json.dump(res, open(OUT / "cme_quartic.json", "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
