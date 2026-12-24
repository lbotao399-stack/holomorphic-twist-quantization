#!/usr/bin/env python3
"""Stage 25: one-loop s_1 of composite operators in BMHV DR,
    s_1 O = LIM { [E_O].Gamma^(1) + [Delta_0 (x) O].Gamma^(1) }   (field part, Phi^dd = 0, O(xi)),
E_O = (S_d, O_d) - P_d.  Operators (colour indices A, B free):
    ff   = f^A f^B                (letter word frak f frak f; E = E_f^A f^B + f^A E_f^B)
    flb<a> = f^A lambdabar_a^B   (a = 0: +dot, 1: -dot;  E = E_f^A lambdabar^B)
    fl<a>  = f^A lambda_a^B      (a = 0: +, 1: -; not closed: s_0 lambda_a != 0; E = E_f^A lambda_a^B)
    fc   = f^A c^B                (ghost letter; E = E_f^A c^B)
Output: stage25/out/s1_<op>_<channel>.json with, per colour structure and external-momentum monomial, the pole
(n^0) and the finite part -2 R_1, in units 1/(16 pi^2), as arrays over the external components.
Usage: python3 run_s1.py [op ...]
"""
import itertools, json, sys, time
from pathlib import Path
import numpy as np
import bmhv as B
import model as MD

OUT = Path(__file__).resolve().parent / "out"
OUT.mkdir(exist_ok=True)

gg, g3, gh, D0 = MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon(), MD.delta0()
MIX = MD.mixing()
ORD = [gg, g3, gh]


def vsum(name, *vs):
    terms = [t for v in vs for t in v.terms]
    return B.Vertex(name, terms, 0)


def operators():
    Ef = lambda c: B.Vertex("Ef", MD.E_f(c), 0)
    fp = lambda c: B.Vertex("f", MD.f_part(c), 0)
    ops = {}
    ops["ff"] = dict(E=vsum("E_ff", MD.product(MD.E_f("A"), MD.f_part("B"), "x"),
                            MD.product(MD.f_part("A"), MD.E_f("B"), "y")),
                     O=MD.product(MD.f_part("A"), MD.f_part("B"), "ff"))
    for a in range(2):
        ops[f"flb{a}"] = dict(E=MD.product(MD.E_f("A"), MD.spinor_component(2 + a, "B"), "E"),
                              O=MD.product(MD.f_part("A"), MD.spinor_component(2 + a, "B"), "O"))
        ops[f"fl{a}"] = dict(E=MD.product(MD.E_f("A"), MD.spinor_component(a, "B"), "E"),
                             O=MD.product(MD.f_part("A"), MD.spinor_component(a, "B"), "O"))
    for a in range(2):
        ops[f"fdc{a}"] = dict(E=MD.product(MD.E_f("A"), MD.ghost_dc(a, "B"), "E"),
                              O=MD.product(MD.f_part("A"), MD.ghost_dc(a, "B"), "O"))
    for a in range(2):
        ops[f"lbf{a}"] = dict(E=MD.scaled(MD.product(MD.spinor_component(2 + a, "A"), MD.E_f("B"), "E"), -1),
                              O=MD.product(MD.spinor_component(2 + a, "A"), MD.f_part("B"), "O"))
        ops[f"dcf{a}"] = dict(E=MD.scaled(MD.product(MD.ghost_dc(a, "A"), MD.E_f("B"), "E"), -1),
                              O=MD.product(MD.ghost_dc(a, "A"), MD.f_part("B"), "O"))
    ops["cf"] = dict(E=MD.scaled(MD.product(MD.ghost_c("A"), MD.E_f("B"), "E"), -1),
                     O=MD.product(MD.ghost_c("A"), MD.f_part("B"), "O"))
    for a in range(2):
        for b in range(2):
            ops[f"lblb{a}{b}"] = dict(E=B.Vertex("zero", [], 0),
                                      O=MD.product(MD.spinor_component(2 + a, "A"), MD.spinor_component(2 + b, "B"), "O"))
    for a in range(2):
        for b in range(2):
            ops[f"lbdc{a}{b}"] = dict(E=B.Vertex("zero", [], 0),
                                      O=MD.product(MD.spinor_component(2 + a, "A"), MD.ghost_dc(b, "B"), "O"))
    ops["fc"] = dict(E=MD.product(MD.E_f("A"), MD.ghost_c("B"), "E"),
                     O=MD.product(MD.f_part("A"), MD.ghost_c("B"), "O"))
    for k, v in ops.items():
        v["odd"] = not (k == "ff" or k.startswith("lblb") or k.startswith("lbdc"))
    return ops


CHANNELS = {
    "ff": [("g1_L", [("L", 0, "C")], 1), ("g2_LV", [("L", 0, "C"), ("V", 1, "D")], 2)],
    "flb": [("g1_V", [("V", 0, "C")], 1), ("g2_LL", [("L", 0, "C"), ("L", 1, "D")], 2),
            ("g2_VV", [("V", 0, "C"), ("V", 1, "D")], 2), ("g2_ccb", [("c", 0, "C"), ("cb", 1, "D")], 2)],
    "fdc": [("g2_Lc", [("L", 0, "C"), ("c", 1, "D")], 2), ("g2_LL", [("L", 0, "C"), ("L", 1, "D")], 2),
            ("g2_VV", [("V", 0, "C"), ("V", 1, "D")], 2)],
    "lbdc": [("g2_LV", [("L", 0, "C"), ("V", 1, "D")], 2), ("g2_LL", [("L", 0, "C"), ("L", 1, "D")], 2), ("g2_Lc", [("L", 0, "C"), ("c", 1, "D")], 2),
             ("g2_VV", [("V", 0, "C"), ("V", 1, "D")], 2)],
    "lblb": [("g2_LV", [("L", 0, "C"), ("V", 1, "D")], 2)],
    "fc": [("g1_c", [("c", 0, "C")], 1), ("g2_Lc", [("L", 0, "C"), ("c", 1, "D")], 2),
           ("g2_LL", [("L", 0, "C"), ("L", 1, "D")], 2),
           ("g2_LV_cb", [("L", 0, "C"), ("V", 1, "D")], 2)],
}


def channels(op):
    if op == "ff":
        return CHANNELS["ff"]
    if op.startswith("lbdc"):
        return CHANNELS["lbdc"]
    if op.startswith("lblb"):
        return CHANNELS["lblb"]
    if op.startswith("fdc") or op.startswith("dcf") or op == "cf":
        return CHANNELS["fdc"]
    if op.startswith("lbf"):
        return CHANNELS["flb"]
    if op.startswith("flb") or op.startswith("fl"):
        return CHANNELS["flb"]
    return CHANNELS["fc"]


def sequences(order, with_delta, xi2=False):
    seqs = []
    for L in range(0, order + 1):
        for s in itertools.product(ORD, repeat=L):
            seqs.append(list(s))
    if xi2:
        # exactly one O(xi) mixing vertex (O(xi^2) contributions)
        seqs = [s[:p] + [MIX] + s[p:] for s in seqs for p in range(len(s) + 1)]
    if with_delta:
        out = []
        for s in seqs:
            for pos in range(len(s) + 1):
                out.append(s[:pos] + [D0] + s[pos:])
        return out
    return seqs


def tojson(res):
    out = {}
    for ck, d in res.items():
        key = json.dumps(ck)
        out[key] = {}
        for ee, dd in d.items():
            ent = {}
            for npow, arr in dd.items():
                a = np.asarray(arr)
                if np.abs(a).max() < 1e-12:
                    continue
                ent[str(npow)] = [[float(x.real), float(x.imag)] for x in a.reshape(-1)] + [list(a.shape)]
            if ent:
                out[key][" ".join(map(str, ee))] = ent
        if not out[key]:
            del out[key]
    return out


def run(op):
    ops = operators()
    spec = ops[op]
    for cname, ext, order in channels(op):
        t0 = time.time()
        eng = B.Engine(n_ext=len(ext), emax=3 if order == 1 else 2)
        ring = B.Ring(MD.Model, eng)
        total = {}
        parts = [("E", spec["E"], False, False), ("Delta0", spec["O"], True, False)]
        if XI2:
            parts += [("E_xi2", spec["E"], False, True), ("Delta0_xi2", spec["O"], True, True)]
        for part, X, wd, x2 in parts:
            acc = {}
            for seq in sequences(order, wd, x2):
                if wd and sum(v.order for v in seq) > order:
                    continue
                res = ring.run(X, seq, ext, order=order)
                for ck, d in res.items():
                    for ee, dd in d.items():
                        for npow, arr in dd.items():
                            slot = acc.setdefault(ck, {}).setdefault(ee, {})
                            slot[npow] = slot.get(npow, 0) + arr
            if part.startswith("Delta0") and spec.get("odd"):
                acc = {ck: {ee: {k: -v for k, v in dd.items()} for ee, dd in d.items()} for ck, d in acc.items()}
            total[part] = tojson(acc)
        json.dump(dict(op=op, channel=cname, externals=ext, order=order, results=total),
                  open(OUT / f"s1_{op}_{cname}.json", "w"), indent=0)
        print(op, cname, "done in %.1fs" % (time.time() - t0),
              {p: len(v) for p, v in total.items()}, flush=True)


XI2 = "--xi2" in sys.argv
if XI2:
    sys.argv.remove("--xi2")

if __name__ == "__main__":
    ops = sys.argv[1:] or list(operators())
    for op in ops:
        run(op)

