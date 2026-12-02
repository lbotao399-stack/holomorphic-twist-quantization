#!/usr/bin/env python3
"""Stage 36 copy of stage35/ch06_explicit/pergraph.py (graph-by-graph one-loop kernel, single attachment, open colour),
with the cut graphs integrated to ALL orders in 1/eps (allorders.AllOrders: finite part, 1/eps, 1/eps^2, ...; log(eps)
asserted absent) so that the power poles of individual standard-gauge graphs with derivative letters are displayed.
Output: out/pg_<X><dX>_<Y><dY>_<theory>_<cfg>.json, each graph with keys 'eps^-k'.  Original docstring follows.
Stage 35 (ch06 explicit): the one-loop two-site kernel of s_1 split GRAPH BY GRAPH, in the standard gauge G0
and the split gauge GS, from the validated Stage 23/24/31/33 engine (manuscript component action, Costello heat
kernel, exact Q(i, sqrt2) arithmetic, gl(N) double-line colour, adjoint chiral multiplet).

Operator: the single attachment X(k1) Y(-k3) of two letters (open colour components as in
stage33/checks/oneloop_product/kernels.py), X, Y in {c, b (= fhat), g (= phibar), be (= psihat_+)}, with optional
holomorphic derivatives D_{+a} on each letter (dX, dY strings of dotted indices, e.g. '1', '12').
Graphs: triangles O - I1(-k1, k2, p1) - I2(-k2, k3, p2) with the cut K_eps on line m in {1, 2, 3} and propagators
on the other two lines.  A GRAPH is (m, the field carried by each of the six internal leg ends):
    line 1: O-end at k1, I1-end at -k1;  line 2: I1-end at k2, I2-end at -k2;  line 3: I2-end at k3, O-end at -k3.
The sum over graphs is the engine total of kernels.py (checked in this script: `total_check`).
Sign conventions are exactly those of kernels.py / step13_operator.py (article d_P, weight exp(-S/hbar),
s_1 = -(MK.triangle) per cut placement; odd O carries the source eta first and s_1(O) = -(eta coefficient)).
Units: coefficients of 1/(16 pi^2); log(3/2) kept as a separate part; 1/eps parts recorded.

Usage: python3 pergraph.py X Y [--dX 1] [--dY 12] [--cfg B] [--theory gauge|wbar|matter] [--gauges G0,GS]
Writes out/pg_<X><dX>_<Y><dY>_<theory>_<cfg>.json
"""
from pathlib import Path
import argparse, itertools, json, sys, time
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from allorders import AllOrders
sys.path.insert(0, str(ROOT / "stage31" / "oneloop"))
import ol_engine as E  # noqa: E402

QP, MK, MC, Exact = E.QP, E.MK, E.MC, E.Exact
NP, NF, NAMES = MC.NP, MC.NF, MC.NAMES
BS, CS = E.BSYM, E.CSYM
THEORIES = {"gauge": ("pure_gauge", "gauge_matter"), "wbar": ("pure_gauge", "gauge_matter", "Wbar"),
            "matter": ("pure_gauge", "gauge_matter", "W", "Wbar")}
CONFIGS = {  # same as stage33 kernels.py
    "A": dict(N=2, X=(0, 1), Y=(1, 0), p1=(0, 1), p2=(1, 0), m0=(0, 0)),
    "B": dict(N=2, X=(0, 0), Y=(1, 1), p1=(0, 1), p2=(1, 0), m0=(0, 1)),
    "C": dict(N=2, X=(0, 1), Y=(1, 0), p1=(1, 0), p2=(0, 1), m0=(1, 1)),
    "E3": dict(N=3, X=(0, 1), Y=(1, 2), p1=(0, 1), p2=(1, 2), m0=(0, 2)),
    "F3": dict(N=3, X=(0, 0), Y=(1, 2), p1=(0, 2), p2=(1, 0), m0=(1, 2)),
}


def rev(c):
    return tuple(c)[::-1]


def split_by_modes(md, poly, modes):
    """{signature: subpolynomial}, signature = field index (0..39) of the generator at each of the given modes"""
    out = {}
    want = [md.idx[m] for m in modes]
    for mono, c in poly.items():
        if not c:
            continue
        sig = []
        for w in want:
            gs = [g for g in mono if g != md.eta and g // NP == w]
            assert len(gs) == 1, (md.describe(mono), modes)
            sig.append(gs[0] % NP)
        out.setdefault(tuple(sig), {})[mono] = c
    return out


def connectivity(md, edges, DG):
    """prop_ok[e][(f, h)]: the propagator on line e joins field index f at k_e with h at -k_e (both orders)"""
    S = md.S
    ok = {}
    for e in (1, 2, 3):
        ok[e] = set()
        for f in range(2 * NF):
            for h in range(2 * NF):
                a = md.idx[f"k{e}"] * NP + f
                b = md.idx[f"-k{e}"] * NP + h
                poly = S.mul({(a,): Exact.const(1)}, {(b,): Exact.const(1)})
                if not poly:
                    continue
                res = S.clean(MC.physical_propagator(md, edges[e], DG[e], poly))
                if res:
                    ok[e].add((f, h))
    return ok


def cut_ok(f, h):
    return abs(f - h) == NF


def triangle_part(md, edges, DG, O, I1, I2, m):
    """MK.triangle restricted to one cut placement m"""
    S = md.S
    if m == 1:
        T1K = MC.physical_heat(md, edges[1], O, I1)
        UKP = MK.cross_propagator(md, edges[3], DG[3], T1K, I2)
        return MC.physical_propagator(md, edges[2], DG[2], UKP)
    T1P = MK.cross_propagator(md, edges[1], DG[1], O, I1)
    if m == 2:
        UPP = MK.cross_propagator(md, edges[3], DG[3], T1P, I2)
        return S.scale(-1, edges[2].laplacian(1)(UPP))
    UPK = MC.physical_heat(md, edges[3], T1P, I2)
    return MC.physical_propagator(md, edges[2], DG[2], UPK)


def exact_str(c):
    return str(sp.expand(c.sym() if hasattr(c, "sym") else c))


GAUGINO = {"l1": 6, "l2": 7}   # the physical gaugino letter lbar_adot, engine components bar_lambda_dot+ (1), dot- (2)


def letter(md, name, mode, dots):
    """engine letter (iota column) or the bare gaugino component lbar_adot, with holomorphic derivatives"""
    if name not in GAUGINO:
        return md.letter(name, mode, dots)
    deriv = sp.Integer(1)
    for da in dots:
        deriv *= sum(sp.I * MC.SIG[mu][0, int(da) - 1] * md.momS[mode][mu] for mu in range(4))
    return {(md.idx[mode] * NP + GAUGINO[name],): Exact.const(sp.expand(deriv))}


def run(X, Y, dX="", dY="", cfgname="B", theory="gauge", keys=("G0", "GS"), bubbles=True):
    t0 = time.time()
    sectors = THEORIES[theory]
    cfg = CONFIGS[cfgname]
    N = cfg["N"]
    md = QP.PairModes()
    S = md.S
    O = S.mul(letter(md, X, "k1", dX), letter(md, Y, "-k3", dY))
    odd = S.parity(O) == 1
    if odd:
        O = S.mul({(md.eta,): Exact.const(1)}, O)
    edges = {e: MC.edge_space(md, e) for e in (1, 2, 3)}
    DG = {key: {e: S.derivation(md.lifted(E.DATA, key, [f"k{e}", f"-k{e}"])[0], 1) for e in (1, 2, 3)} for key in keys}
    conn = {key: connectivity(md, edges, DG[key]) for key in keys}
    base = {"k1": cfg["X"], "-k1": rev(cfg["X"]), "-k3": cfg["Y"], "k3": rev(cfg["Y"]),
            "p1": cfg["p1"], "-p1": rev(cfg["p1"]), "p2": cfg["p2"], "-p2": rev(cfg["p2"]),
            "-p0": cfg["m0"], "p0": rev(cfg["m0"])}
    md.colour.update(base)
    EXT2 = ["p1", "p2"]
    Osplit = split_by_modes(md, O, ["k1", "-k3"])
    graphs = {}          # (key, m, o1, i1a, i1b, i2a, i2b, o3) -> raw polynomial (sum over k2 colours)
    totals = {(key, m): {} for key in keys for m in (1, 2, 3)}
    for c, d in itertools.product(range(N), repeat=2):
        md.colour.update({"k2": (c, d), "-k2": (d, c)})
        I1 = E.vertex(md, ["-k1", "k2", "p1"], sectors)
        I2 = E.vertex(md, ["-k2", "k3", "p2"], sectors)
        if not I1 or not I2:
            continue
        I1s = split_by_modes(md, I1, ["-k1", "k2"])
        I2s = split_by_modes(md, I2, ["-k2", "k3"])
        for key in keys:
            P = conn[key]
            for (o1, o3), Op in Osplit.items():
                for (i1a, i1b), I1p in I1s.items():
                    l1c, l1p = cut_ok(o1, i1a), (o1, i1a) in P[1]
                    if not (l1c or l1p):
                        continue
                    for (i2a, i2b), I2p in I2s.items():
                        l2c, l2p = cut_ok(i1b, i2a), (i1b, i2a) in P[2]
                        l3c, l3p = cut_ok(i2b, o3), (i2b, o3) in P[3]
                        for m, need in ((1, l1c and l2p and l3p), (2, l1p and l2c and l3p), (3, l1p and l2p and l3c)):
                            if not need:
                                continue
                            part = triangle_part(md, edges, DG[key], Op, I1p, I2p, m)
                            part = S.clean(S.scale(-1, E.keep_external(md, part, EXT2)))
                            if not part:
                                continue
                            gk = (key, m, o1, i1a, i1b, i2a, i2b, o3)
                            graphs[gk] = S.add(graphs.get(gk, {}), part)
                            totals[key, m] = S.add(totals[key, m], part)
        print("k2 colour", (c, d), "graphs", len(graphs), round(time.time() - t0, 1), flush=True)
    # control: the unsplit triangle (kernels.py algorithm) must equal the sum of graphs
    control = {(key, m): {} for key in keys for m in (1, 2, 3)}
    for c, d in itertools.product(range(N), repeat=2):
        md.colour.update({"k2": (c, d), "-k2": (d, c)})
        I1 = E.vertex(md, ["-k1", "k2", "p1"], sectors)
        I2 = E.vertex(md, ["-k2", "k3", "p2"], sectors)
        if not I1 or not I2:
            continue
        for key in keys:
            parts = MK.triangle(md, edges, DG[key], O, I1, I2)
            for m in (1, 2, 3):
                control[key, m] = S.add(control[key, m], S.scale(-1, E.keep_external(md, parts[m], EXT2)))
    total_check = {f"{key}{m}": not S.clean(S.add(control[key, m], S.scale(-1, totals[key, m])))
                   for key in keys for m in (1, 2, 3)}
    print("total_check", total_check, flush=True)
    # integrate graph by graph
    AO3 = AllOrders([[0, 0, 0, 0], list(BS), [x + y for x, y in zip(BS, CS)]], E.BASE)
    out_graphs = []
    for gk, poly in graphs.items():
        key, m = gk[0], gk[1]
        acc = {}
        for mono, coef in poly.items():
            for k, v in AO3.integrate(coef, m).items():
                acc.setdefault(k, {})[mono] = sp.expand(acc.get(k, {}).get(mono, 0) + v)
        acc = {k: {mm: v for mm, v in d.items() if v != 0} for k, d in acc.items()}
        acc = {k: d for k, d in acc.items() if d}
        if not acc:
            continue
        out_graphs.append({
            "gauge": key, "cut": m,
            "legs": {"line1": [NAMES[gk[2]] + "@O", NAMES[gk[3]] + "@I1"],
                     "line2": [NAMES[gk[4]] + "@I1", NAMES[gk[5]] + "@I2"],
                     "line3": [NAMES[gk[6]] + "@I2", NAMES[gk[7]] + "@O"]},
            **{f"eps^-{k}": [{"fields": md.describe(mm), "coefficient": str(v)} for mm, v in d.items()]
               for k, d in sorted(acc.items())}})
    res = {"pair": [X, dX, Y, dY], "config": cfgname, "colours": {k: list(v) for k, v in cfg.items() if k != "N"},
           "N": N, "theory": theory, "sectors": list(sectors), "odd_source_eta": odd, "total_check": total_check,
           "units": "coefficient of 1/(16 pi^2); outputs at p1 (momentum b, adjacent to X) and p2 (momentum c); "
                    "contribution of each graph to s_1(single attachment); odd O: s_1(O) = -(eta coefficient)",
           "graphs": out_graphs}
    if bubbles:
        Q4 = E.quartic(md, ["-k1", "k3", "p1", "p2"], sectors)
        I0 = E.vertex(md, ["-k1", "k3", "-p0"], sectors)
        bint = E.Integrator([[0, 0, 0, 0], [x + y for x, y in zip(BS, CS)]])
        bres = {}
        for tag, Vx, ext in (("quartic", Q4, EXT2), ("2to1", I0, ["-p0"])):
            for key in keys:
                fin, div = {}, {}
                if Vx:
                    for m, o, cidx in (("1", "k3", 1), ("3", "k1", 2)):
                        cq = E.propagate(md, o, key, E.cut(md, "k" + m, Vx, O))
                        cq = E.keep_external(md, cq, ext)
                        for mono, v in E.integrate_poly(S, cq, lambda x: bint.cut_fin(x, cidx)).items():
                            fin[mono] = sp.expand(fin.get(mono, 0) + v)
                        for mono, v in E.integrate_poly(S, cq, lambda x: bint.cut_div(x, cidx)).items():
                            div[mono] = sp.expand(div.get(mono, 0) + v)
                bres[f"{tag}_{key}"] = {"finite": E.show_sym(md, fin), "1/eps": E.show_sym(md, div)}
        res["bubbles"] = bres
    res["seconds"] = round(time.time() - t0, 1)
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("X")
    ap.add_argument("Y")
    ap.add_argument("--dX", default="")
    ap.add_argument("--dY", default="")
    ap.add_argument("--cfg", default="B")
    ap.add_argument("--theory", default="gauge")
    ap.add_argument("--gauges", default="G0,GS")
    ap.add_argument("--no-bubbles", action="store_true")
    a = ap.parse_args()
    r = run(a.X, a.Y, a.dX, a.dY, a.cfg, a.theory, tuple(a.gauges.split(",")), not a.no_bubbles)
    tag = f"{a.X}{a.dX}_{a.Y}{a.dY}_{a.theory}_{a.cfg}"
    (HERE / "out" / f"pg_{tag}.json").write_text(json.dumps(r, indent=1) + "\n")
    print(tag, "graphs", len(r["graphs"]), "seconds", r["seconds"], "check", r["total_check"])
