#!/usr/bin/env python3
"""Stage 34 / complex_rep: open-index one-loop graphs through a two-letter monomial of the restricted theory
(gl(NG) with R = N + Nbar + singlets, W = y S Qt.Q + y S^3/3, Wbar likewise), Costello heat kernel, exact.

Operator: the single attachment  X^{cX}(k1) Y^{cY}(-k3)  (open colour components, holomorphic derivatives dX, dY);
letters c, b (= f), g (= phibar), be (= Psi = psihat_+), lb1, lb2 (= lambdabar_{dot+}, lambdabar_{dot-}).
Graphs with the loop through the two letters (every field on every line and leg, sectors pure_gauge, gauge_matter, W,
Wbar; V-D mixing of G0 included through the free propagator matrix):
  T   triangle  O - I1(-k1,k2,p1) - I2(-k2,k3,p2): cut on each of the three lines (G0 and GS), and unmarked (G0);
  Q   bubble    O - Q4(-k1,k3,p1,p2) (quartic vertices): cut (G0, GS) and unmarked (G0);
  B1  bubble    O - I(-k1,k3,-p0): 2 -> 1 letters, cut (G0, GS) and unmarked (G0).
Internal colour k2 and all output colours are summed / enumerated; outputs are recorded per output colour pair.
Sign and weight conventions exactly as stage33/checks/oneloop_product/kernels.py (cut parts) and
stage31/oneloop/step13_operator.py (unmarked parts), single attachment (bubble weight 1):
  s_1 contributions:  -(engine cut triangle);  +d_P{V,O}_Kcheck for bubbles;  odd O: eta prepended, s_1(O) = -(eta coeff)
  O^(1) contributions (unmarked):  +T (article d_P = -engine, three lines),  -Q, -B1;  O^CT_1 = A_O log eps - B_O/eps.
Units: coefficients of 1/(16 pi^2).
Usage: python3 cr_kernels.py NG NT X dX Y dY [cX cY ...] [--su]  (colours 'ij'; '-' = no derivative; default: all;
       --su: internal gauge line projected onto su(NG), output file kern_NG..NT..su_*)
Writes out/kern_NG{NG}NT{NT}_{X}{dX}_{Y}{dY}.json (merged with existing configs)
"""
import itertools, json, os, sys, time
import sympy as sp

import cr_engine as CE

E, MC, MK, QP, Exact = CE.E, CE.MC, CE.MK, CE.QP, CE.Exact
BS, CS = E.BSYM, E.CSYM
KEYS = ("G0", "GS")
SU = os.environ.get("CR_SU", "0") == "1" or "--su" in sys.argv   # project the internal gauge line k2 onto su(NG)


def run_config(md, X, dX, Y, dY, cX, cY, table, tri_int, bub_int, proj, edges, DG):
    S = md.S
    t0 = time.time()
    rev = CE.rev
    md.colour.update({"k1": cX, "-k1": rev(cX), "-k3": cY, "k3": rev(cY)})
    O = S.mul(CE.letter(md, X, "k1", dX), CE.letter(md, Y, "-k3", dY))
    odd = S.parity(O) == 1
    if odd:
        O = S.mul({(md.eta,): Exact.const(1)}, O)
    EXT2, EXT1 = ["p1", "p2"], ["-p0"]
    acc = {}                       # (cp1, cp2) -> {tag: poly}

    def add(cp, tag, poly):
        d = acc.setdefault(cp, {})
        d[tag] = S.add(d.get(tag, {}), poly)

    cols = CE.colours()
    I1cache = {}
    for ck2, cp1 in itertools.product(cols, cols):
        if not CE.trace_nonzero([rev(cX), ck2, cp1]):
            continue
        md.colour.update({"k2": ck2, "-k2": rev(ck2), "p1": cp1, "-p1": rev(cp1)})
        I1 = CE.vertex(md, ["-k1", "k2", "p1"])
        if not I1:
            continue
        T1P = {k: MK.cross_propagator(md, edges[1], DG[k][1], O, I1) for k in KEYS}
        T1K = MC.physical_heat(md, edges[1], O, I1)
        # su(NG): the internal line k2 on a diagonal gauge colour (i,i) also connects to (j,j) with weight -1/NG
        # (propagator delta_ij - 1/NG of the traceless generators); the colour of -k2 is then set independently
        ends = [(rev(ck2), 1)]
        if SU and ck2[0] == ck2[1] and ck2[0] < CE.CFG["NG"]:
            ends += [((j, j), -sp.Rational(1, CE.CFG["NG"])) for j in range(CE.CFG["NG"])]
        for (cm2, wgt), cp2 in itertools.product(ends, cols):
            if not CE.trace_nonzero([cm2, rev(cY), cp2]):
                continue
            md.colour.update({"p2": cp2, "-p2": rev(cp2), "-k2": cm2})
            I2 = CE.vertex(md, ["-k2", "k3", "p2"])
            md.colour.update({"-k2": rev(ck2)})
            if not I2:
                continue
            if wgt != 1:
                I2 = S.scale(Exact.const(wgt), I2)
            for k in KEYS:
                UPP = MK.cross_propagator(md, edges[3], DG[k][3], T1P[k], I2)
                UKP = MK.cross_propagator(md, edges[3], DG[k][3], T1K, I2)
                UPK = MC.physical_heat(md, edges[3], T1P[k], I2)
                parts = {1: MC.physical_propagator(md, edges[2], DG[k][2], UKP),
                         2: S.scale(-1, edges[2].laplacian(1)(UPP)),
                         3: MC.physical_propagator(md, edges[2], DG[k][2], UPK)}
                for m in (1, 2, 3):
                    add((cp1, cp2), f"T_cut{m}_{k}", S.scale(-1, E.keep_external(md, parts[m], EXT2)))
                if k == "G0":
                    un = MC.physical_propagator(md, edges[2], DG[k][2], UPP)
                    add((cp1, cp2), "T_un", S.scale(-1, E.keep_external(md, un, EXT2)))
    # quartic bubbles
    for cp1, cp2 in itertools.product(cols, cols):
        if not CE.trace_nonzero([rev(cX), rev(cY), cp1, cp2]):
            continue
        md.colour.update({"p1": cp1, "-p1": rev(cp1), "p2": cp2, "-p2": rev(cp2)})
        Q4 = CE.quartic(md, ["-k1", "k3", "p1", "p2"])
        if not Q4:
            continue
        for k in KEYS:
            for m, o in (("1", "k3"), ("3", "k1")):
                cq = E.propagate(md, o, k, E.cut(md, "k" + m, Q4, O))
                add((cp1, cp2), f"Q_cut{m}_{k}", E.keep_external(md, cq, EXT2))
        unq = E.propagate(md, "k1", "G0", E.propagate(md, "k3", "G0", S.mul(O, Q4)))
        add((cp1, cp2), "Q_un", S.scale(-1, E.keep_external(md, unq, EXT2)))
    # 2 -> 1 bubbles
    for m0 in cols:
        if not CE.trace_nonzero([rev(cX), rev(cY), m0]):
            continue
        md.colour.update({"-p0": m0, "p0": rev(m0)})
        I0 = CE.vertex(md, ["-k1", "k3", "-p0"])
        if not I0:
            continue
        for k in KEYS:
            for m, o in (("1", "k3"), ("3", "k1")):
                cq = E.propagate(md, o, k, E.cut(md, "k" + m, I0, O))
                add(("B1", m0), f"B1_cut{m}_{k}", E.keep_external(md, cq, EXT1))
        unq = E.propagate(md, "k1", "G0", E.propagate(md, "k3", "G0", S.mul(O, I0)))
        add(("B1", m0), "B1_un", S.scale(-1, E.keep_external(md, unq, EXT1)))
    # integrate
    out = {}
    for cp, d in acc.items():
        rec = {}
        if cp[0] == "B1":
            for k in KEYS:
                fin, div = {}, {}
                for m, cidx in (("1", 1), ("3", 2)):
                    p = d.get(f"B1_cut{m}_{k}", {})
                    for mono, v in E.integrate_poly(S, p, lambda x: bub_int.cut_fin(x, cidx)).items():
                        fin[mono] = sp.expand(fin.get(mono, 0) + v)
                    for mono, v in E.integrate_poly(S, p, lambda x: bub_int.cut_div(x, cidx)).items():
                        div[mono] = sp.expand(div.get(mono, 0) + v)
                rec[f"B1 cut finite {k}"] = CE.show_sym(md, fin)
                rec[f"B1 cut 1/eps {k}"] = CE.show_sym(md, div)
            p = d.get("B1_un", {})
            rec["B1 unmarked log(L/eps)"] = CE.show_sym(md, E.integrate_poly(S, p, bub_int.un_log))
            rec["B1 unmarked 1/eps"] = CE.show_sym(md, E.integrate_poly(S, p, bub_int.un_div))
            rec = {kk: vv for kk, vv in rec.items() if vv}
            if rec:
                out[f"B1|{cp[1][0]}{cp[1][1]}"] = rec
            continue
        for k in KEYS:
            rats, logs, pows = {}, {}, {}
            for m in (1, 2, 3):
                for mono, coef in d.get(f"T_cut{m}_{k}", {}).items():
                    r, l = table.integrate(coef, m)
                    rats[mono] = rats.get(mono, Exact()) + r
                    logs[mono] = logs.get(mono, Exact()) + l
                    pows[mono] = pows.get(mono, Exact()) + table.integrate_divergence(coef, m)
            rats, logs, pows = S.clean(rats), S.clean(logs), S.clean(pows)
            qfin, qdiv = {}, {}
            for m, cidx in (("1", 1), ("3", 2)):
                p = d.get(f"Q_cut{m}_{k}", {})
                for mono, v in E.integrate_poly(S, p, lambda x: bub_int.cut_fin(x, cidx)).items():
                    qfin[mono] = sp.expand(qfin.get(mono, 0) + v)
                for mono, v in E.integrate_poly(S, p, lambda x: bub_int.cut_div(x, cidx)).items():
                    qdiv[mono] = sp.expand(qdiv.get(mono, 0) + v)
            rec[f"T raw rational {k}"] = CE.show(md, rats)
            rec[f"T raw log(3/2) {k}"] = CE.show(md, logs)
            rec[f"T raw 1/eps {k}"] = CE.show(md, pows)
            rec[f"T class rational {k}"] = CE.show(md, S.clean(proj(rats)))
            rec[f"T class log(3/2) {k}"] = CE.show(md, S.clean(proj(logs)))
            rec[f"Q cut finite {k}"] = CE.show_sym(md, {m_: v for m_, v in qfin.items() if v != 0})
            rec[f"Q cut 1/eps {k}"] = CE.show_sym(md, {m_: v for m_, v in qdiv.items() if v != 0})
        # unmarked (G0): triangle + quartic bubble
        A, B, B2 = {}, {}, {}
        for tag, I_ in (("T_un", tri_int), ("Q_un", bub_int)):
            p = d.get(tag, {})
            for dst, fn in ((A, I_.un_log), (B, I_.un_div), (B2, I_.un_div2)):
                for mono, v in E.integrate_poly(S, p, fn).items():
                    dst[mono] = sp.expand(dst.get(mono, 0) + v)
        for tag, I_ in (("T_un", tri_int), ("Q_un", bub_int)):
            rec[f"unmarked log(L/eps) {tag[0]} G0"] = CE.show_sym(md, E.integrate_poly(S, d.get(tag, {}), I_.un_log))
        rec["unmarked log(L/eps) A_O G0"] = CE.show_sym(md, A)
        rec["unmarked 1/eps B_O G0"] = CE.show_sym(md, B)
        rec["unmarked 1/eps^2 G0"] = CE.show_sym(md, B2)
        rec = {kk: vv for kk, vv in rec.items() if vv}
        if rec:
            out[f"{cp[0][0]}{cp[0][1]}|{cp[1][0]}{cp[1][1]}"] = rec
    return {"odd_source_eta": odd, "outputs": out, "seconds": round(time.time() - t0, 1)}


def default_colour_pairs(X, Y):
    cx = CE.gauge_colours() if CE.LETTER_KIND[X] == "gauge" else CE.matter_colours()
    cy = CE.gauge_colours() if CE.LETTER_KIND[Y] == "gauge" else CE.matter_colours()
    return list(itertools.product(cx, cy))


def main():
    a = [x for x in sys.argv[1:] if x != "--su"]
    NG, NT = int(a[0]), int(a[1])
    X, dX, Y, dY = a[2], a[3], a[4], a[5]
    dX = "" if dX == "-" else dX
    dY = "" if dY == "-" else dY
    CE.configure(NG, NT)
    if len(a) > 6:
        cl = a[6:]
        pairs = [((int(cl[i][0]), int(cl[i][1])), (int(cl[i + 1][0]), int(cl[i + 1][1]))) for i in range(0, len(cl), 2)]
    else:
        pairs = default_colour_pairs(X, Y)
    md = CE.BlockPairModes()
    S = md.S
    edges = {e: MC.edge_space(md, e) for e in (1, 2, 3)}
    DG = {k: {e: S.derivation(md.lifted(E.DATA, k, [f"k{e}", f"-k{e}"])[0], 1) for e in (1, 2, 3)} for k in KEYS}
    table = MK.IntegralTable()
    tri_int = E.Integrator([[0, 0, 0, 0], list(BS), [x + y for x, y in zip(BS, CS)]])
    bub_int = E.Integrator([[0, 0, 0, 0], [x + y for x, y in zip(BS, CS)]])
    proj = QP.projector(md)
    path = CE.OUT / f"kern_NG{NG}NT{NT}{'su' if SU else ''}_{X}{dX}_{Y}{dY}.json"
    res = json.load(open(path)) if path.exists() else {"pair": [X, dX, Y, dY], "NG": NG, "NT": NT, "configs": {}}
    t0 = time.time()
    for cX, cY in pairs:
        key = f"{cX[0]}{cX[1]}|{cY[0]}{cY[1]}"
        if key in res["configs"]:
            continue
        r = run_config(md, X, dX, Y, dY, cX, cY, table, tri_int, bub_int, proj, edges, DG)
        res["configs"][key] = r
        print(key, "outputs", len(r["outputs"]), "s", r["seconds"], "total", round(time.time() - t0, 1), flush=True)
        CE.dump(path, res)
    CE.dump(path, res)


if __name__ == "__main__":
    main()
