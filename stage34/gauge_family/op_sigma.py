#!/usr/bin/env python3
"""Stage 34 / gauge_family, operator graphs: the sigma-dependent part of the one-loop graphs through a two-letter
operator O = tr(X Y) (letters c, b = f-hat, g = phibar, be = psi-hat_+, holomorphic derivatives D_{+a}), in the
covariant gauge family, gl(2) adjoint benchmark (all sectors; y, ybar formal), exactly as stage31/oneloop/
step13_operator.py does at sigma = 1 (same modes, colours, weights), so that

    graphs(sigma) = graphs(sigma = 1) [stage31 out/op_*.json] + delta(sigma)   (this script).

delta(sigma) consists of
  (D)  the graphs of stage31 with at least one line carrying dG = G_sigma - G0 instead of G0
       (triangle O-I1-I2, quartic bubble O-Q4, 2->1 bubble O-I0), every cut placement and the unmarked graph;
  (I)  the graphs with one or more two-point d_susy vertices inserted on loop lines (lines G_sigma), every cut
       placement (the cut may sit on either side of an insertion) and the unmarked graph.
Each class is kept separately in the output.  Weights: s_1 and O^(1) contributions = -chain (sigma_engine), bubbles
x 1/2 (both attachments of O, stage31).  Units 1/(16 pi^2); gl(2) colours E01 at p1 = b, E10 at p2 = c, single leg
at -p0 = b + c with E00.  For odd O the source eta is prepended and s_1(O) = -(eta coefficient).

Usage: python3 op_sigma.py X dX Y dY [gauge|matter] [--fullcheck]   ('-' = no derivative)
Writes out/opsig_<X><dX>_<Y><dY>_<theory>.json
"""
import itertools, os, sys, time
import sympy as sp

import sigma_engine as SE
from sigma_engine import E, MC, QP, Exact, chain, dsusy_vertex, acc_sym, clean_sym, show_sym, dump, OUT, SIG

MODES = {"k1": (1, 0, 0), "k1x": (1, 0, 0), "k2": (1, -1, 0), "k2x": (1, -1, 0), "k3": (1, -1, -1),
         "k3x": (1, -1, -1), "p1": (0, 1, 0), "p2": (0, 0, 1), "p0": (0, -1, -1)}
EXT2, EXT1 = ["p1", "p2"], ["-p0"]
HALF = Exact.const(sp.Rational(1, 2))


class OpModes(E.GenModes):
    letter = QP.PairModes.letter

    def operator(self, X, dX, Y, dY, m1, m2):
        S = self.S
        out = {}
        for mX, mY in ((m1, m2), (m2, m1)):
            out = S.add(out, S.mul(self.letter(X, mX, dX), self.letter(Y, mY, dY)))
        return out


def layout(kind, ins):
    """vertex/edge layout of a loop through O.  kind: 'T' (triangle), 'Q' (quartic bubble), 'B1' (2->1 bubble);
    ins: set of line indices carrying a d_susy insertion (T: 1,2,3; Q, B1: 1,3).
    returns (list of vertex specs, list of edges, O modes, output legs)"""
    specs, edges = [], ["k1"]
    last = "k1"
    if 1 in ins:
        specs.append(("D", ["-k1", "k1x"]))
        edges.append("k1x")
        last = "k1x"
    if kind == "T":
        specs.append(("I", ["-" + last, "k2", "p1"]))
        last = "k2"
        edges.append("k2")
        if 2 in ins:
            specs.append(("D", ["-k2", "k2x"]))
            edges.append("k2x")
            last = "k2x"
        specs.append(("I", ["-" + last, "k3", "p2"]))
        ext = EXT2
    elif kind == "Q":
        specs.append(("Q", ["-" + last, "k3", "p1", "p2"]))
        ext = EXT2
    else:
        specs.append(("I", ["-" + last, "k3", "-p0"]))
        ext = EXT1
    last = "k3"
    edges.append("k3")
    if 3 in ins:
        specs.append(("D", ["-k3", "k3x"]))
        edges.append("k3x")
        last = "k3x"
    return specs, edges, ("k1", "-" + last), ext


VECTOR = set(MC.BLOCKS[0][1])


def k2_filter(md, poly, block):
    """keep the monomials whose generator on the internal modes k2, -k2, k2x, -k2x lies in the given block"""
    if block is None:
        return poly
    ks = {md.idx[m] for m in ("k2", "-k2", "k2x", "-k2x")}
    out = {}
    for mono, c in poly.items():
        ok = True
        for g in mono:
            if g != md.eta and g // E.NP in ks:
                ok = ((g % E.NP) in VECTOR) == (block == "vector")
        if ok:
            out[mono] = c
    return out


TIMES = {}
NOCACHE = os.environ.get("OPSIG_NOCACHE") == "1"     # low-memory mode: no memo of open chains
CLEARV = os.environ.get("OPSIG_CLEARV") == "1"
CCLEAR = os.environ.get("OPSIG_CCLEAR") == "1"


def open_operator(md, X, dX, Y, dY, omodes, open_op):
    """X_{cX} Y_{cY} on the two O legs: the attachments whose leg colours match (letters in the order X, Y)"""
    S = md.S
    out = {}
    for mX, mY in ((omodes[0], omodes[1]), (omodes[1], omodes[0])):
        if md.colour[mX] == tuple(open_op[0]) and md.colour[mY] == tuple(open_op[1]):
            out = S.add(out, S.mul(md.letter(X, mX, dX), md.letter(Y, mY, dY)))
    return out


def run(X, dX, Y, dY, theory="matter", fullcheck=False, k2block=None, qsectors=None, checkzero=False,
        ncol=2, ext_colours=None, modes_cls=None, tag_suffix="", units=None, open_op=None, visit_graph=None):
    """k2block: restrict the internal triangle line to the 'vector' or 'chiral' block (triangles only);
    qsectors: run only the bubbles, with the quartic vertex restricted to these sectors (colour classification)"""
    t0 = time.time()
    sectors = {"gauge": ("pure_gauge", "gauge_matter"), "matter": E.SECTORS_ALL}[theory]
    md = (modes_cls or OpModes)(MODES)
    S = md.S
    eta = {(md.eta,): Exact.const(1)}
    xc = ext_colours or {"p1": (0, 1), "p2": (1, 0), "p0": (0, 0)}
    probe = md.operator(X, dX, Y, dY, "k1", "-k3")
    odd = S.parity(probe) == 1
    # numerators: (class, kind, ins, cut index or 'un') -> polynomial (contribution to s_1 / O^(1), weights applied)
    num = {}

    def add(key, poly):
        if poly:
            num[key] = S.add(num.get(key, {}), poly)

    variants = []
    for kind, lines in (("T", (1, 2, 3)), ("Q", (1, 3)), ("B1", (1, 3))):
        for r in range(0, len(lines) + 1):
            for ins in itertools.combinations(lines, r):
                variants.append((kind, frozenset(ins)))
    if k2block:
        variants = [v for v in variants if v[0] == "T"]
    if qsectors:
        variants = [v for v in variants if v[0] == "Q"]
    cacheV = {}                                       # vertices keyed by modes and colours, kept for all configs
    only = os.environ.get("OPSIG_CONFIGS")          # profiling aid, e.g. "0010,0100"
    if open_op is None:
        # traced operator tr(X Y): the two legs of O carry (a, b) and (b, a), summed
        configs = [((a, b), (a, b), (c, d)) for a, b, c, d in itertools.product(range(ncol), repeat=4)]
    else:
        # open-colour operator X_{cX} Y_{cY} (one component, coefficient 1): leg k1 and leg -k3 of O carry the
        # colours of its two letters, in both attachments; the internal line k2 is summed
        cX, cY = open_op
        legs = list(dict.fromkeys([(tuple(cX), tuple(cY)[::-1]), (tuple(cY), tuple(cX)[::-1])]))
        configs = [(k1c, k3c, (c, d)) for k1c, k3c in legs for c, d in itertools.product(range(ncol), repeat=2)]
    for k1c, k3c, (c, d) in configs:
        a, b = k1c
        if only and f"{a}{b}{c}{d}" not in only.split(","):
            continue
        col = {"k1": k1c, "k1x": k1c, "k3": k3c, "k3x": k3c, "k2": (c, d), "k2x": (c, d),
               "p1": xc["p1"], "p2": xc["p2"], "p0": xc["p0"]}
        for m, cc in col.items():
            md.set_colour(m, cc)
        if (c, d) != (0, 0):
            # only the triangle has the internal colour (c, d); the bubbles use (c, d) = (0, 0) once (stage31)
            vlist = [v for v in variants if v[0] == "T"]
        else:
            vlist = variants
        ccache = {}
        cacheO = {}           # keeps every vertex object alive for the whole colour config (cache keys use id())
        for kind, ins in vlist:
            tv = time.time()
            if CCLEAR:
                ccache.clear()     # memo of open chains kept within one graph family only
            specs, edges, omodes, ext = layout(kind, ins)
            if omodes not in cacheO:
                O = md.operator(X, dX, Y, dY, *omodes) if open_op is None else \
                    open_operator(md, X, dX, Y, dY, omodes, open_op)
                if odd:
                    O = S.mul(eta, O)
                cacheO[omodes] = O
            O = cacheO[omodes]
            verts = [O]
            empty = False
            for typ, modes in specs:
                key = (typ, tuple(modes), tuple(md.colour[m] for m in modes))
                if key not in cacheV:
                    if typ == "I":
                        cacheV[key] = k2_filter(md, E.vertex(md, modes, sectors), k2block)
                    elif typ == "Q":
                        cacheV[key] = E.quartic(md, modes, qsectors or sectors)
                    else:
                        cacheV[key] = dsusy_vertex(md, *modes)
                if not cacheV[key]:
                    empty = True
                    break
                verts.append(cacheV[key])
            if empty:
                continue
            w = HALF if kind != "T" else Exact.const(1)
            nE = len(edges)
            cls = "I" if ins else "D"
            if visit_graph is not None:
                visit_graph(md, kind, ins, verts, edges, w)
                continue
            for cut_at in [None] + list(range(nE)):
                tag = "un" if cut_at is None else cut_at + 1
                # every uncut line is G_sigma = G0 + (sigma - 1) E with E sigma-free (sigma_engine): expand the graph
                # in the lines carrying E; the term with no E line is the sigma = 1 value, which is the stage31 graph
                # (class D) or vanishes after the sum over cut placements (class I: G0 Delta G0 = 0, [Delta, G0] = 0)
                uncut = [i for i in range(nE) if i != cut_at]
                for choice in itertools.product(("G0p", "E"), repeat=len(uncut)):
                    nE_lines = choice.count("E")
                    if nE_lines == 0 and not (checkzero and ins):
                        continue
                    keys = ["G0p"] * nE
                    for i, k in zip(uncut, choice):
                        keys[i] = k
                    res = E.keep_external(md, chain(md, verts, edges, keys, cut_at, cache=None if NOCACHE else ccache), ext)
                    if not res:
                        continue
                    fac = Exact.const(-(SIG - 1) ** nE_lines) * w
                    add((cls if nE_lines else "ZERO", kind, ins, tag), S.scale(fac, res))
                if fullcheck and kind == "T" and not ins:
                    resF = E.keep_external(md, chain(md, verts, edges, ["Gs"] * nE, cut_at, cache=ccache), ext)
                    res0 = E.keep_external(md, chain(md, verts, edges, ["G0"] * nE, cut_at), ext)
                    add(("FULLDIFF", kind, ins, tag), S.scale(-w, S.sub(resF, res0)))
            TIMES[(kind, tuple(sorted(ins)))] = TIMES.get((kind, tuple(sorted(ins))), 0) + time.time() - tv
        SE._DG_CACHE.clear(); SE._ES_CACHE.clear()
        if CLEARV:
            cacheV.clear()     # low-memory mode: vertices rebuilt per colour configuration
        print("colour", (k1c, k3c, (c, d)), len(num), sum(len(v) for v in num.values()), round(time.time() - t0, 1),
              flush=True)

    if visit_graph is not None:
        return

    # integrate
    integ = {}
    out = {}
    nterms = {f"{k[0]}|{k[1]}|{sorted(k[2])}|{k[3]}": len(v) for k, v in num.items()}
    cacheV.clear()
    for key in list(num):
        poly = num.pop(key)          # free each numerator once integrated (peak memory)
        cls, kind, ins, tag = key
        specs, edges, omodes, ext = layout(kind, ins)
        tkey = tuple(edges)
        if tkey not in integ:
            integ[tkey] = E.Integrator(SE.shifts_of(md, edges))
        I = integ[tkey]
        part = {}
        if tag == "un":
            part["log"] = E.integrate_poly(S, poly, I.un_log)
            part["div"] = E.integrate_poly(S, poly, I.un_div)
            part["div2"] = E.integrate_poly(S, poly, I.un_div2)
        else:
            part["fin"] = E.integrate_poly(S, poly, lambda x: I.cut_fin(x, tag))
            part["div"] = E.integrate_poly(S, poly, lambda x: I.cut_div(x, tag))
        out[key] = part
    print("integrated", round(time.time() - t0, 1), flush=True)

    def collect(pred, field, ext):
        d = {}
        for (cls, kind, ins, tag), part in out.items():
            if pred(cls, kind, ins, tag) and field in part:
                if (kind == "B1") != (ext == "1"):
                    continue
                acc_sym(d, part[field])
        return clean_sym(d)

    res = {"pair": [X, dX, Y, dY], "theory": theory, "sectors": list(sectors), "odd_source_eta": odd,
           "gauge": "covariant sigma family, delta = graphs(sigma) - graphs(sigma=1); sigma symbolic",
           "units": units or "1/(16 pi^2); gl(2) colours E01 at p1=b, E10 at p2=c; single leg at -p0=b+c (E00)",
           "conventions": "O^(1) = graphs; O^CT_1(eps) = A_O log(eps) - B_O/eps; cut parts are contributions to "
                          "s_1 O; odd O: s_1(O) = -(eta coefficient); classes D (dG lines) and I (d_susy insertions)",
           "numerator_terms": nterms}
    for ext, lab in (("2", ""), ("1", "2to1_")):
        for cls in ("D", "I", "all"):
            pc = (lambda c, k, i, t, cls=cls: c == cls or (cls == "all" and c in ("D", "I")))
            res[f"{lab}delta_A_O_log[{cls}]"] = show_sym(md, collect(lambda c, k, i, t: pc(c, k, i, t) and t == "un", "log", ext))
            res[f"{lab}delta_B_O_1/eps[{cls}]"] = show_sym(md, collect(lambda c, k, i, t: pc(c, k, i, t) and t == "un", "div", ext))
            res[f"{lab}delta_1/eps^2[{cls}]"] = show_sym(md, collect(lambda c, k, i, t: pc(c, k, i, t) and t == "un", "div2", ext))
            res[f"{lab}delta_cut_finite[{cls}]"] = show_sym(md, collect(lambda c, k, i, t: pc(c, k, i, t) and t != "un", "fin", ext))
            res[f"{lab}delta_cut_1/eps[{cls}]"] = show_sym(md, collect(lambda c, k, i, t: pc(c, k, i, t) and t != "un", "div", ext))
    if fullcheck:
        okF = {}
        for field, pred in (("log", lambda c, k, i, t: t == "un"), ("fin", lambda c, k, i, t: t != "un")):
            a = collect(lambda c, k, i, t: c == "FULLDIFF" and pred(c, k, i, t), field, "2")
            b = collect(lambda c, k, i, t: c == "D" and k == "T" and pred(c, k, i, t), field, "2")
            okF[field] = not clean_sym({m: a.get(m, 0) - b.get(m, 0) for m in set(a) | set(b)})
        res["fullcheck: triangle(G_sigma) - triangle(G0) == sum of dG combinations"] = okF
        print("fullcheck", okF, flush=True)
    if checkzero:
        z = {}
        for field in ("log", "div", "div2", "fin"):
            for ext_ in ("2", "1"):
                d = collect(lambda c, k, i, t: c == "ZERO", field, ext_)
                z[f"{field}/{ext_}"] = show_sym(md, d)
        res["checkzero: insertion graphs at sigma=1 (no E line), summed over cut placements"] = z
        print("checkzero", {k: len(v) for k, v in z.items()}, flush=True)
    res["per_variant"] = {f"{k[0]}|{k[1]}|{sorted(k[2])}|{k[3]}": {f: show_sym(md, clean_sym(v)) for f, v in p.items()}
                          for k, p in out.items()}
    res["seconds"] = round(time.time() - t0, 1)
    res["seconds_per_variant"] = {f"{k[0]}{list(k[1])}": round(v, 1) for k, v in TIMES.items()}
    tag = f"{X}{dX}_{Y}{dY}_{theory}" + (f"_k2{k2block}" if k2block else "") + \
        (f"_Q{'+'.join(qsectors)}" if qsectors else "") + tag_suffix + os.environ.get("OPSIG_TAG", "")
    res["colour_split"] = {"k2block": k2block, "qsectors": qsectors}
    dump(OUT / f"opsig_{tag}.json", res)
    print(tag, {k: len(v) for k, v in res.items() if isinstance(v, list)}, res["seconds"], flush=True)
    return res


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    X, dX, Y, dY = (args + ["", "", "", ""])[:4]
    dX = "" if dX == "-" else dX
    dY = "" if dY == "-" else dY
    theory = args[4] if len(args) > 4 else "matter"
    k2b = next((a.split("=")[1] for a in sys.argv if a.startswith("--k2=")), None)
    qs = next((tuple(a.split("=")[1].split("+")) for a in sys.argv if a.startswith("--q=")), None)
    run(X, dX, Y, dY, theory, "--fullcheck" in sys.argv, k2b, qs, "--checkzero" in sys.argv)
