#!/usr/bin/env python3
"""Stage 36 / audit Ch6-2: one-loop graphs through a two-letter operator with holomorphic derivatives, ALL orders of
the eps -> 0 expansion, standard gauge G0 (or split gauge GS).

Adapted from stage31/oneloop/step13_operator.py (validated conventions; stage35 copy with the gauge key) with:
  * the cut graphs integrated to all orders (allorders.py): finite part, 1/eps, 1/eps^2, ...; log(eps) is asserted
    absent; finite and 1/eps parts cross-checked against the stage12 tables (IntegralTable) term by term;
  * the two attachments of tr(X Y) kept separately (att1: X on line k1 next to the output p1, Y on line k3 next to p2;
    att2: the reverse), per cut line m;
  * the 2 -> 1 bubbles for both diagonal colours of the single output leg (E00, E11), for s^(1)(A_1) in the lock.
Operator O = tr(X Y) (gl(2) double line, letters c, b = fhat, g = phibar, be = psihat_+ of stage24/q1_pairs.py, with
holomorphic derivatives D_{+a}), external legs p1 = b (E01), p2 = c (E10); single leg at -p0 = b + c.
Conventions (stage31): O^(1) = +T - Q - B1 graphs; O^CT_1(eps) = A_O log eps - B_O/eps - B2_O/eps^2; cut contributions
are contributions to s_1 O; odd O carries the source eta and s_1(O) = -(eta coefficient).  Units 1/(16 pi^2).
Usage: python3 ch62_op.py X dX Y dY [gauge|matter|pure] [--gauge G0|GS] [--cut-only]   ('-' = no derivative)
Writes out/op_<gauge>_<X><dX>_<Y><dY>_<theory>.json
"""
from pathlib import Path
import argparse, itertools, json, sys, time
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage31" / "oneloop"))
import ol_engine as E  # noqa: E402
from allorders import AllOrders  # noqa: E402

QP, MK, MC, Exact = E.QP, E.MK, E.MC, E.Exact
BS, CS = E.BSYM, E.CSYM
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)
SECT = {"pure": ("pure_gauge",), "gauge": ("pure_gauge", "gauge_matter"), "matter": E.SECTORS_ALL}


def vertex(md, triple, sectors):
    md.active = list(triple) + [md.negof[m] for m in triple]
    V = MC.vertices(md, triple)
    md.active = list(md.modes)
    out = {}
    for key in sectors:
        out = md.S.add(out, V[key])
    return out


def show(md, d):
    return [{"fields": md.describe(m), "coefficient": str(v)} for m, v in d.items() if v != 0]


def run(X, dX, Y, dY, theory, gkey, cut_only):
    t0 = time.time()
    sectors = SECT[theory]
    md = QP.PairModes()
    S = md.S
    W = Exact.const(sp.Rational(1, 2))
    att = {1: S.mul(md.letter(X, "k1", dX), md.letter(Y, "-k3", dY)),
           2: S.mul(md.letter(X, "-k3", dX), md.letter(Y, "k1", dY))}
    odd = S.parity(S.add(att[1], att[2])) == 1
    if odd:
        att = {i: S.mul({(md.eta,): Exact.const(1)}, o) for i, o in att.items()}
    O = S.add(att[1], att[2])
    edges = {e: MC.edge_space(md, e) for e in (1, 2, 3)}
    DG = {e: S.derivation(md.lifted(E.DATA, gkey, [f"k{e}", f"-k{e}"])[0], 1) for e in (1, 2, 3)}
    EXT2, EXT1 = ["p1", "p2"], ["-p0"]
    num = {"T_un": {}}
    for i in (1, 2):
        for m in (1, 2, 3):
            num[f"T_cut{m}_att{i}"] = {}
    for tag in ("Q_un", "Q_cut1", "Q_cut3"):
        num[tag] = {}
    for col in ("00", "11"):
        for tag in ("B1_un", "B1_cut1", "B1_cut3"):
            num[f"{tag}_{col}"] = {}
    for a, b, c, d in itertools.product(range(2), repeat=4):
        md.colour.update({"k1": (a, b), "-k1": (b, a), "k3": (a, b), "-k3": (b, a),
                          "k2": (c, d), "-k2": (d, c), "p1": (0, 1), "-p1": (1, 0), "p2": (1, 0), "-p2": (0, 1),
                          "p0": (0, 0), "-p0": (0, 0)})
        I1, I2 = vertex(md, ["-k1", "k2", "p1"], sectors), vertex(md, ["-k2", "k3", "p2"], sectors)
        if not cut_only and I1 and I2:
            T1P = MK.cross_propagator(md, edges[1], DG[1], O, I1)
            UPP = MK.cross_propagator(md, edges[3], DG[3], T1P, I2)
            un = MC.physical_propagator(md, edges[2], DG[2], UPP)
            num["T_un"] = S.add(num["T_un"], S.scale(-1, E.keep_external(md, un, EXT2)))
        if I1 and I2:
            for i in (1, 2):
                parts = MK.triangle(md, edges, DG, att[i], I1, I2)
                for m in (1, 2, 3):
                    key = f"T_cut{m}_att{i}"
                    num[key] = S.add(num[key], S.scale(-1, E.keep_external(md, parts[m], EXT2)))
        if c == 0 and d == 0:
            Q4 = E.quartic(md, ["-k1", "k3", "p1", "p2"], sectors)
            jobs = [("Q", Q4, EXT2, "")]
            for col in ((0, 0), (1, 1)):
                md.colour.update({"p0": col, "-p0": col})
                I0 = vertex(md, ["-k1", "k3", "-p0"], sectors)
                jobs.append(("B1", I0, EXT1, "_" + "".join(map(str, col))))
            md.colour.update({"p0": (0, 0), "-p0": (0, 0)})
            for tag, Vx, ext, suf in jobs:
                if not Vx:
                    continue
                if tag == "B1":
                    md.colour.update({"p0": tuple(map(int, suf[1:])), "-p0": tuple(map(int, suf[1:]))})
                if not cut_only:
                    unq = E.propagate(md, "k1", gkey, E.propagate(md, "k3", gkey, S.mul(O, Vx)))
                    num[f"{tag}_un{suf}"] = S.add(num[f"{tag}_un{suf}"], S.scale(-W, E.keep_external(md, unq, ext)))
                for m, o in (("1", "k3"), ("3", "k1")):
                    cq = E.propagate(md, o, gkey, E.cut(md, "k" + m, Vx, O))
                    num[f"{tag}_cut{m}{suf}"] = S.add(num[f"{tag}_cut{m}{suf}"],
                                                       S.scale(W, E.keep_external(md, cq, ext)))
            md.colour.update({"p0": (0, 0), "-p0": (0, 0)})
        print("colour", (a, b, c, d), {k: len(v) for k, v in num.items() if v}, round(time.time() - t0, 1),
              flush=True)

    tri_shifts = [[0, 0, 0, 0], list(BS), [x + y for x, y in zip(BS, CS)]]
    bub_shifts = [[0, 0, 0, 0], [x + y for x, y in zip(BS, CS)]]
    AO3, AO2 = AllOrders(tri_shifts, E.BASE), AllOrders(bub_shifts, E.BASE)
    tri, bub = E.Integrator(tri_shifts), E.Integrator(bub_shifts)
    table = MK.IntegralTable()
    res = {"pair": [X, dX, Y, dY], "theory": theory, "sectors": list(sectors), "gauge": gkey,
           "odd_source_eta": odd,
           "units": "1/(16 pi^2); gl(2): E01 at p1 = b, E10 at p2 = c; single leg at -p0 = b + c (E00 or E11)",
           "conventions": "O^CT_1 = A_O log eps - B_O/eps - B2_O/eps^2 (+ 2->1: A_1, B_1); cut parts = contributions "
                          "to s_1 O, keyed by the power k of 1/eps (k = 0: finite, with log3_2); odd O: s_1(O) = "
                          "-(eta coefficient)",
           "numerator_terms": {k: len(v) for k, v in num.items()}}
    crosscheck = True
    cut = {}
    for i in (1, 2):
        for m in (1, 2, 3):
            acc = {}
            for mono, coef in num[f"T_cut{m}_att{i}"].items():
                parts = AO3.integrate(coef, m)
                # cross-check finite and 1/eps against the stage12 tables
                r, l = table.integrate(coef, m)
                ref0 = sp.expand(r.sym() + l.sym() * sp.Symbol("log3_2"))
                ref1 = sp.expand(table.integrate_divergence(coef, m).sym())
                if sp.expand(parts.get(0, 0) - ref0) != 0 or sp.expand(parts.get(1, 0) - ref1) != 0:
                    crosscheck = False
                for k, v in parts.items():
                    acc.setdefault(k, {})[mono] = sp.expand(acc.get(k, {}).get(mono, 0) + v)
            cut[(i, m)] = {k: {mm: v for mm, v in d.items() if v != 0} for k, d in acc.items()}
    res["cut triangles: all-order integrator = stage12 tables at k = 0, 1"] = crosscheck
    res["cut triangles"] = {f"att{i} cut{m}": {f"eps^-{k}": show(md, d) for k, d in sorted(v.items()) if d}
                            for (i, m), v in cut.items()}
    # bubbles (quartic two-leg, 2->1 one-leg), cut parts to all orders
    for tag, sufs in (("Q", [""]), ("B1", ["_00", "_11"])):
        for suf in sufs:
            acc = {}
            for m, cidx in (("1", 1), ("3", 2)):
                for mono, coef in num[f"{tag}_cut{m}{suf}"].items():
                    parts = AO2.integrate(coef, cidx)
                    if sp.expand(parts.get(0, 0) - bub.cut_fin(coef, cidx)) != 0 or \
                            sp.expand(parts.get(1, 0) - bub.cut_div(coef, cidx)) != 0:
                        crosscheck = False
                    for k, v in parts.items():
                        acc.setdefault(k, {})[mono] = sp.expand(acc.get(k, {}).get(mono, 0) + v)
            res[f"{tag}{suf} cut bubbles"] = {f"eps^-{k}": show(md, {mm: v for mm, v in d.items() if v != 0})
                                              for k, d in sorted(acc.items())}
    res["all cut parts cross-checked (k = 0, 1)"] = crosscheck
    if not cut_only:
        def integ(poly, fn):
            return {m: v for m, v in E.integrate_poly(S, poly, fn).items() if v != 0}
        un = {}
        for nm, I, key in (("T", tri, "T_un"), ("Q", bub, "Q_un")):
            un[nm] = {"log": integ(num[key], I.un_log), "1/eps": integ(num[key], I.un_div),
                      "1/eps^2": integ(num[key], I.un_div2)}
        tot = {}
        for part in ("log", "1/eps", "1/eps^2"):
            d = {}
            for nm in ("T", "Q"):
                for mono, v in un[nm][part].items():
                    d[mono] = sp.expand(d.get(mono, 0) + v)
            tot[part] = {m: v for m, v in d.items() if v != 0}
        res["unmarked_log(L/eps)_A_O"] = show(md, tot["log"])
        res["unmarked_1/eps_B_O"] = show(md, tot["1/eps"])
        res["unmarked_1/eps^2_B2_O"] = show(md, tot["1/eps^2"])
        for col in ("00", "11"):
            p = num[f"B1_un_{col}"]
            res[f"2to1_unmarked_log_A_1_{col}"] = show(md, integ(p, bub.un_log))
            res[f"2to1_unmarked_1/eps_B_1_{col}"] = show(md, integ(p, bub.un_div))
            res[f"2to1_unmarked_1/eps^2_{col}"] = show(md, integ(p, bub.un_div2))
    res["seconds"] = round(time.time() - t0, 1)
    tag = f"{gkey}_{X}{dX}_{Y}{dY}_{theory}"
    (OUT / f"op_{tag}.json").write_text(json.dumps(res, indent=1, default=str) + "\n")
    print(tag, "done", res["seconds"], "crosscheck", crosscheck, flush=True)
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("X"); ap.add_argument("dX"); ap.add_argument("Y"); ap.add_argument("dY")
    ap.add_argument("theory", nargs="?", default="gauge")
    ap.add_argument("--gauge", default="G0")
    ap.add_argument("--cut-only", action="store_true")
    a = ap.parse_args()
    run(a.X, "" if a.dX == "-" else a.dX, a.Y, "" if a.dY == "-" else a.dY, a.theory, a.gauge, a.cut_only)
