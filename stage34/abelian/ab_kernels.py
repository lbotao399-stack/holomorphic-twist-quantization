#!/usr/bin/env python3
"""Stage 34 / abelian: open-colour two-site kernels of s_1, resolved by the colour and the multiplet of the internal line.

Engine: Stage 23/24/31 (manuscript component action of Definition def:n1-bv-action, Costello heat kernel, exact
Q(i, sqrt2)[b, c, g, y, ybar] arithmetic, gl(N) double-line colour), all four sectors (pure gauge, gauge-matter, W, Wbar;
y, ybar formal), gauges G0 (standard) and GS (split).  The matter multiplet is the adjoint of gl(N).

Reductive gauge algebras as consistent truncations.  For a subalgebra h of gl(N) spanned by matrix units (the Cartan
u(1)^N, or the block algebra gl(2) + gl(1) inside gl(3)), setting to zero every vector-multiplet field (V, lambda,
lambdabar, D, c, c', B' and their antifields) whose colour lies outside h gives the BV action of the h gauge theory
with matter in gl(N)|_h.  Its graphs are exactly the graphs of the gl(N) engine in which every vector-multiplet line and
leg carries a colour of h.  The script therefore computes, for each internal colour K of the line k2 and each multiplet
of that line ('v' = vector block, 'c' = chiral block), the contribution to s_1 of the single attachment X(k1) Y(-k3)
(no trace) with fixed external colours.  Any model is a sum over (K, block) plus a filter on the external channels
(ab_analysis.py):

    full gl(N):        all K, both blocks;
    u(1)^N (Cartan):   chiral block all K, vector block K diagonal;    (N = 2: U(1) with charges +-1, two neutral singlets)
    gl(2)+gl(1):       chiral block all K, vector block K in the blocks {0,1}x{0,1} and (2,2)    (SU(2) x U(1) x U(1)).

Graphs (loop through the two letters, orders g^2, g y, g ybar, y ybar):
  T   triangle O - I1(-k1, k2, p1) - I2(-k2, k3, p2), the cut K_eps on each of the three lines in turn;
  Q   bubble   O - Q4(-k1, k3, p1, p2) through the quartic vertices;
  B1  bubble   O - I(-k1, k3, -p0) (2 -> 1 letters).
Sign conventions exactly as stage33/checks/oneloop_product/kernels.py (s_1 = -(MK.triangle); odd O: eta prepended,
s_1(O) = -(eta coefficient), applied in ab_analysis.py).

Usage: python3 ab_kernels.py X Y CONFIG [GAUGES]   X, Y in {c, b, g, be}; CONFIG in CONFIGS; GAUGES e.g. G0,GS (default)
Writes out/kern_<X>_<Y>_<CONFIG>.json
"""
from pathlib import Path
import itertools, json, sys, time
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage31" / "oneloop"))
import ol_engine as E  # noqa: E402
from q1_analyze import hol_class  # noqa: E402  (stage24 is on sys.path through ol_engine)

QP, MK, MC, Exact = E.QP, E.MK, E.MC, E.Exact
NP = MC.NP
SECTORS = ("pure_gauge", "gauge_matter", "W", "Wbar")
BS, CS = E.BSYM, E.CSYM
VEC = set(range(0, 12)) | set(range(20, 32))      # vector-multiplet fields and antifields (per mode)
CHI = set(range(12, 20)) | set(range(32, 40))     # chiral-multiplet fields and antifields

# (X at k1, Y at -k3, output at p1, output at p2, single output at -p0): gl(N) matrix units (i, j)
CONFIGS = {
    # gl(2)
    "c1": dict(N=2, X=(0, 1), Y=(1, 0), p1=(0, 0), p2=(1, 1), m0=(0, 0)),
    "c2": dict(N=2, X=(0, 1), Y=(1, 0), p1=(0, 1), p2=(1, 0), m0=(0, 0)),
    "c3": dict(N=2, X=(0, 0), Y=(1, 1), p1=(0, 1), p2=(1, 0), m0=(0, 1)),
    "c4": dict(N=2, X=(0, 0), Y=(0, 0), p1=(1, 0), p2=(0, 1), m0=(0, 0)),
    "c5": dict(N=2, X=(0, 1), Y=(0, 0), p1=(0, 0), p2=(0, 1), m0=(0, 1)),
    "c6": dict(N=2, X=(0, 0), Y=(0, 1), p1=(0, 1), p2=(0, 0), m0=(0, 1)),
    "c7": dict(N=2, X=(0, 1), Y=(1, 0), p1=(1, 1), p2=(0, 0), m0=(1, 1)),
    "c8": dict(N=2, X=(0, 1), Y=(1, 1), p1=(0, 1), p2=(1, 1), m0=(0, 1)),
    # gl(3)
    "d1": dict(N=3, X=(0, 2), Y=(2, 0), p1=(0, 0), p2=(2, 2), m0=(0, 0)),
    "d2": dict(N=3, X=(0, 2), Y=(2, 1), p1=(0, 1), p2=(2, 2), m0=(0, 1)),
    "d3": dict(N=3, X=(0, 0), Y=(2, 2), p1=(0, 2), p2=(2, 0), m0=(0, 0)),
    "d4": dict(N=3, X=(0, 1), Y=(1, 0), p1=(0, 2), p2=(2, 0), m0=(0, 0)),
    "d5": dict(N=3, X=(0, 1), Y=(1, 2), p1=(0, 2), p2=(2, 2), m0=(0, 2)),
    "d6": dict(N=3, X=(0, 2), Y=(2, 2), p1=(0, 0), p2=(0, 2), m0=(0, 2)),
    "d7": dict(N=3, X=(2, 2), Y=(0, 2), p1=(0, 2), p2=(0, 0), m0=(0, 2)),
    "d8": dict(N=3, X=(0, 2), Y=(1, 0), p1=(0, 0), p2=(1, 2), m0=(1, 2)),
}


def rev(c):
    return tuple(c)[::-1]


def show(md, poly):
    return [{"fields": md.describe(m), "coefficient": str(sp.expand(c.sym() if hasattr(c, "sym") else c))}
            for m, c in poly.items() if c]


def show_sym(md, d):
    return [{"fields": md.describe(m), "coefficient": str(v)} for m, v in d.items() if v != 0]


def edge_block(md, e, block):
    """heat-kernel pairing space of the line of mode e, restricted to one multiplet ('v', 'c') or both ('all')"""
    sel = {md.idx[f"k{e}"], md.idx[f"-k{e}"]}
    keep = VEC if block == "v" else CHI if block == "c" else VEC | CHI
    return MC.Space(md.S.par, [(f, a) for f, a in md.S.pairs if f // NP in sel and f % NP in keep])


def dg_block(md, e, key, block):
    cols, _ = md.lifted(E.DATA, key, [f"k{e}", f"-k{e}"])
    keep = VEC if block == "v" else CHI if block == "c" else VEC | CHI
    cols = {g: col for g, col in cols.items() if g % NP in keep}
    return md.S.derivation(cols, 1)


def hol(entries):
    cls, dropped = hol_class(entries)
    return {f"{a} {b}": str(sp.expand(v)) for (a, b), v in cls.items()}, dropped


def run(X, Y, cfgname, keys=("G0", "GS")):
    t0 = time.time()
    cfg = CONFIGS[cfgname]
    N = cfg["N"]
    md = QP.PairModes()
    S = md.S
    O = S.mul(md.letter(X, "k1", ""), md.letter(Y, "-k3", ""))
    odd = S.parity(O) == 1
    if odd:
        O = S.mul({(md.eta,): Exact.const(1)}, O)
    edges = {e: MC.edge_space(md, e) for e in (1, 3)}
    DG = {key: {e: S.derivation(md.lifted(E.DATA, key, [f"k{e}", f"-k{e}"])[0], 1) for e in (1, 3)} for key in keys}
    E2 = {b: edge_block(md, 2, b) for b in ("v", "c")}
    DG2 = {(key, b): dg_block(md, 2, key, b) for key in keys for b in ("v", "c")}
    base = {"k1": cfg["X"], "-k1": rev(cfg["X"]), "-k3": cfg["Y"], "k3": rev(cfg["Y"]),
            "p1": cfg["p1"], "-p1": rev(cfg["p1"]), "p2": cfg["p2"], "-p2": rev(cfg["p2"]),
            "-p0": cfg["m0"], "p0": rev(cfg["m0"])}
    md.colour.update(base)
    EXT2, EXT1 = ["p1", "p2"], ["-p0"]
    table = MK.IntegralTable()
    proj = QP.projector(md)
    per = {}
    for c, d in itertools.product(range(N), repeat=2):
        md.colour.update({"k2": (c, d), "-k2": (d, c)})
        I1 = E.vertex(md, ["-k1", "k2", "p1"], SECTORS)
        I2 = E.vertex(md, ["-k2", "k3", "p2"], SECTORS)
        if not I1 or not I2:
            continue
        for blk in ("v", "c"):
            for key in keys:
                parts = MK.triangle(md, {1: edges[1], 2: E2[blk], 3: edges[3]},
                                    {1: DG[key][1], 2: DG2[key, blk], 3: DG[key][3]}, O, I1, I2)
                rats, logs, pows = {}, {}, {}
                nraw = 0
                for m in (1, 2, 3):
                    poly = S.scale(-1, E.keep_external(md, parts[m], EXT2))
                    nraw += len(poly)
                    for mono, coef in poly.items():
                        r, l = table.integrate(coef, m)
                        rats[mono] = rats.get(mono, Exact()) + r
                        logs[mono] = logs.get(mono, Exact()) + l
                        pows[mono] = pows.get(mono, Exact()) + table.integrate_divergence(coef, m)
                if nraw == 0:
                    continue
                rats, logs, pows = S.clean(rats), S.clean(logs), S.clean(pows)
                crat, dr = hol(show(md, S.clean(proj(rats))))
                clog, dl = hol(show(md, S.clean(proj(logs))))
                per[f"{c}{d}{blk}{key}"] = {
                    "K": [c, d], "block": blk, "gauge": key, "numerator_terms": nraw,
                    "raw_counts": [len(rats), len(logs), len(pows)],
                    "class_rational": crat, "class_log(3/2)": clog,
                    "raw_1/eps": show(md, pows), "dropped_form_monomials": [dr, dl],
                    "raw_rational": show(md, rats), "raw_log(3/2)": show(md, logs)}
        print("K", (c, d), sorted(k for k in per if k.startswith(f"{c}{d}")), round(time.time() - t0, 1), flush=True)
    # bubbles (no internal colour sum)
    Q4 = E.quartic(md, ["-k1", "k3", "p1", "p2"], SECTORS)
    I0 = E.vertex(md, ["-k1", "k3", "-p0"], SECTORS)
    bint = E.Integrator([[0, 0, 0, 0], [x + y for x, y in zip(BS, CS)]])
    bubbles = {}
    for tag, Vx, ext in (("Q", Q4, EXT2), ("B1", I0, EXT1)):
        for key in keys:
            fin_t, div_t = {}, {}
            if Vx:
                for m, o, cidx in (("1", "k3", 1), ("3", "k1", 2)):
                    cq = E.keep_external(md, E.propagate(md, o, key, E.cut(md, "k" + m, Vx, O)), ext)
                    for mono, v in E.integrate_poly(S, cq, lambda x: bint.cut_fin(x, cidx)).items():
                        fin_t[mono] = sp.expand(fin_t.get(mono, 0) + v)
                    for mono, v in E.integrate_poly(S, cq, lambda x: bint.cut_div(x, cidx)).items():
                        div_t[mono] = sp.expand(div_t.get(mono, 0) + v)
            bubbles[f"{tag}{key}"] = {"finite": show_sym(md, {m: v for m, v in fin_t.items() if v != 0}),
                                      "1/eps": show_sym(md, {m: v for m, v in div_t.items() if v != 0})}
    return {"pair": [X, Y], "config": cfgname, "N": N,
            "colours": {k: list(v) for k, v in cfg.items() if k != "N"},
            "odd_source_eta": odd, "sectors": list(SECTORS), "gauges": list(keys),
            "units": "coefficient of 1/(16 pi^2); outputs at p1 (momentum b, adjacent to X) and p2 (momentum c, adjacent "
                     "to Y); classes on holomorphic legs bp_a = b_{+a}, cp_a = c_{+a}; odd O: s_1(O) = -(eta coefficient)",
            "per_internal_line": per, "bubbles": bubbles, "seconds": round(time.time() - t0, 1)}


if __name__ == "__main__":
    X, Y, cfg = sys.argv[1], sys.argv[2], sys.argv[3]
    gauges = tuple(sys.argv[4].split(",")) if len(sys.argv) > 4 else ("G0", "GS")
    r = run(X, Y, cfg, gauges)
    path = HERE / "out" / f"kern_{X}_{Y}_{cfg}.json"
    path.write_text(json.dumps(r, indent=1) + "\n")
    tot = {}
    for v in r["per_internal_line"].values():
        if v["gauge"] == "G0":
            for ch, val in v["class_rational"].items():
                tot[ch] = sp.expand(tot.get(ch, 0) + sp.sympify(val))
    print(path.name, r["seconds"], "G0 class (full gl(N)):", {k: str(v) for k, v in tot.items() if v != 0})
