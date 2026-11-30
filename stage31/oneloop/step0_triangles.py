#!/usr/bin/env python3
"""Stage 31, Step 0, trilinear part in the ghost channel: the one-loop QME defect O_1^{(3)} on external legs
restricted to {c, lambdabar_+, lambdabar_-} (the fields with a component along the ghost class, Stage 23), standard
gauge G_0.  On this channel the defect is automatically M-closed (M c = M lambdabar = 0), {S_3, F^{(2)}} does not
contribute (F^{(2)} has only V, phi, phibar), no quartic vertex can contribute (it needs two external V or
phi-phibar legs), and the cocycle is M-exact iff its projection Pi(p1)Pi(p2)Pi(p0) vanishes.  That projection is
the holomorphic-anomaly component tr(c d c d c) of H^1 (proportional to the cubic symmetric invariant of the
representation running in the loop; zero for the adjoint).

Graphs: triangle k1 = q, k2 = q - b, k3 = q - b - c with I1(-k1,k2,p1), I2(-k2,k3,p2), I3(-k3,k1,p0), the cut on one
line, and the third vertex from exp(-S/hbar):  - d_P d_P ({I_i, I_j}_Kcheck I_k)  (weight 1).
External colours: p1 E01, p2 E11, p0 E10 (picks the cyclic trace tr(X(p1) Y(p2) Z(p0)) plus tr-trace terms).
Usage: python3 step0_triangles.py pure|gauge|matter
"""
import itertools, json, sys, time
import sympy as sp

import ol_engine as E
from ol_engine import Exact, keep_external, propagate, cut, show_sym, show, dump, OUT

MC, MK = E.MC, E.MK
EXTF = {6, 7, 9}            # bar_lambda_dot+, bar_lambda_dot-, c


class ChanModes(E.GenModes):
    def field(self, index):
        terms = []
        for m in self.active:
            if m.lstrip("-").startswith("p") and index not in EXTF:
                continue
            terms.append((Exact.const(1), (self.idx[m] * E.NP + index,), self.colour[m], self.mom[m]))
        return MC.CF(terms, MC.PARITY[index])


def run(theory):
    t0 = time.time()
    sectors = {"pure": ("pure_gauge",), "gauge": ("pure_gauge", "gauge_matter"), "matter": E.SECTORS_ALL}[theory]
    md = ChanModes({"k1": (1, 0, 0), "k2": (1, -1, 0), "k3": (1, -1, -1), "p1": (0, 1, 0), "p2": (0, 0, 1),
                    "p0": (0, -1, -1)})
    S = md.S
    md.set_colour("p1", (0, 1)); md.set_colour("p2", (1, 1)); md.set_colour("p0", (1, 0))
    EXT = ["p1", "p2", "p0"]
    num = {1: {}, 2: {}, 3: {}}
    for cols in itertools.product(range(2), repeat=6):
        md.set_colour("k1", cols[0:2]); md.set_colour("k2", cols[2:4]); md.set_colour("k3", cols[4:6])
        I1 = E.vertex(md, ["-k1", "k2", "p1"], sectors)
        I2 = E.vertex(md, ["-k2", "k3", "p2"], sectors)
        I3 = E.vertex(md, ["-k3", "k1", "p0"], sectors)
        if not (I1 and I2 and I3):
            continue
        for m, (Vi, Vj, Vk, o1, o2) in {1: (I3, I1, I2, "k2", "k3"), 2: (I1, I2, I3, "k3", "k1"),
                                         3: (I2, I3, I1, "k1", "k2")}.items():
            br = cut(md, f"k{m}", Vi, Vj)
            if not br:
                continue
            val = propagate(md, o1, "G0", propagate(md, o2, "G0", S.mul(br, Vk)))
            num[m] = S.add(num[m], S.scale(-1, keep_external(md, val, EXT)))
        print("colours", cols, {k: len(v) for k, v in num.items()}, round(time.time() - t0, 1), flush=True)
    table = MK.IntegralTable()
    fin_rat, fin_log, div = {}, {}, {}
    for m in (1, 2, 3):
        for mono, coef in num[m].items():
            r, l = table.integrate(coef, m)
            fin_rat[mono] = fin_rat.get(mono, Exact()) + r
            fin_log[mono] = fin_log.get(mono, Exact()) + l
            div[mono] = div.get(mono, Exact()) + table.integrate_divergence(coef, m)
    fin_rat, fin_log, div = S.clean(fin_rat), S.clean(fin_log), S.clean(div)
    proj = E.pi_automorphism(md, EXT)
    M = E.free_derivation(md, EXT)
    res = {"theory": theory, "sectors": list(sectors), "channel": "external legs in {c, lambdabar_+, lambdabar_-}",
           "colours": "p1 E01, p2 E11, p0 E10", "units": "1/(16 pi^2)",
           "numerator_terms": {m: len(v) for m, v in num.items()},
           "defect_rational": show(md, fin_rat), "defect_log3_2": show(md, fin_log), "cut_1/eps": show(md, div)}
    chk = {"M O^(3) = 0 (rational)": not M(fin_rat), "M O^(3) = 0 (log)": not M(fin_log),
           "no 1/eps": not div,
           "class Pi^3 O^(3) = 0 (rational)": not S.clean(proj(fin_rat)),
           "class Pi^3 O^(3) = 0 (log 3/2)": not S.clean(proj(fin_log))}
    res["class_rational"] = show(md, S.clean(proj(fin_rat)))
    res["class_log3_2"] = show(md, S.clean(proj(fin_log)))
    if chk["class Pi^3 O^(3) = 0 (rational)"] and chk["class Pi^3 O^(3) = 0 (log 3/2)"]:
        K = E.homotopy_K(md, EXT)
        F3r, F3l = K(fin_rat), K(fin_log)
        chk["M F^(3) = O^(3) (rational)"] = not S.sub(M(F3r), fin_rat)
        chk["M F^(3) = O^(3) (log)"] = not S.sub(M(F3l), fin_log)
        res["F3_rational"] = show(md, F3r)
        res["F3_log3_2"] = show(md, F3l)
    res["checks"] = chk
    res["seconds"] = round(time.time() - t0, 1)
    print(json.dumps(chk, indent=1), flush=True)
    dump(OUT / f"step0_triangles_{theory}.json", res)


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else "pure")
