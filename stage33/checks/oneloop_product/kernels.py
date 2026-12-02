#!/usr/bin/env python3
"""Stage 33 one-loop product check, step 1: open-colour two-site kernels of s_1 on a letter pair X Y.

Engine: Stage 23/24/31 (manuscript component action, Costello heat kernel, exact Q(i, sqrt2) arithmetic,
gl(N) double-line colour), adjoint chiral multiplet at W = Wbar = 0 (sectors pure_gauge + gauge_matter), every
field on every line and leg, gauges G0 (standard) and GS (split, Pi G0 Pi + q^2 h).

Operator: the single attachment X(k1) Y(-k3) (no trace, no symmetrization), with OPEN colour components:
X carries the matrix component (i,j) and Y the component (k,l); outputs at p1 (momentum b, adjacent to X) and p2
(momentum c, adjacent to Y) carry fixed components; the internal line k2 is summed over all N^2 components.
Graphs (all with the loop through the two letters, order g^2 and g):
  T   triangle  O - I1(-k1,k2,p1) - I2(-k2,k3,p2), the cut K_eps on each of the three lines in turn;
  Q   bubble    O - Q4(-k1,k3,p1,p2), quartic vertices -g^2/4 tr[V,V]^2, -g^2 tr([V,phibar][V,phi]);
  B1  bubble    O - I(-k1,k3,-p0) (2 -> 1 letters), output at -p0 = b + c.
Sign conventions exactly as stage31/oneloop/step13_operator.py (article d_P, weight exp(-S/hbar), the s_1 sign
rule s_1 = -(MK.triangle)); for odd O the source eta is prepended and s_1(O) = -(eta coefficient), eta last.
Bubble weight: 1 (single attachment; the swapped attachment is the same graph after q -> b + c - q).

Usage: python3 kernels.py X Y CONFIG [N]      X, Y in {g, be, c, b};  CONFIG = name in CONFIGS
Writes out/kern_<X>_<Y>_<CONFIG>.json
"""
from pathlib import Path
import itertools, json, sys, time
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "stage31" / "oneloop"))
import ol_engine as E  # noqa: E402

QP, MK, MC, Exact = E.QP, E.MK, E.MC, E.Exact
SECTORS = ("pure_gauge", "gauge_matter")
BS, CS = E.BSYM, E.CSYM

# colours: (X at k1, Y at -k3, output at p1, output at p2, single output at -p0), gl(N) matrix components (i,j)
CONFIGS = {
    "A": dict(N=2, X=(0, 1), Y=(1, 0), p1=(0, 1), p2=(1, 0), m0=(0, 0)),   # D = tr([Z,X~][W,Y~]) = -2
    "B": dict(N=2, X=(0, 0), Y=(1, 1), p1=(0, 1), p2=(1, 0), m0=(0, 1)),   # D = +1
    "C": dict(N=2, X=(0, 1), Y=(1, 0), p1=(1, 0), p2=(0, 1), m0=(1, 1)),   # D = 0, crossed structure = -2
    "D3": dict(N=3, X=(0, 1), Y=(2, 0), p1=(1, 2), p2=(0, 0), m0=(1, 0)),  # gl(3): D = crossed = 0
    "E3": dict(N=3, X=(0, 1), Y=(1, 2), p1=(0, 1), p2=(1, 2), m0=(0, 2)),  # gl(3): D = -1, crossed 0, tr.tr = 1
    "F3": dict(N=3, X=(0, 0), Y=(1, 2), p1=(0, 2), p2=(1, 0), m0=(1, 2)),  # gl(3): D = +1, crossed = +1
}


def rev(c):
    return tuple(c)[::-1]


def show(md, poly):
    return [{"fields": md.describe(m), "coefficient": str(sp.expand(c.sym() if hasattr(c, "sym") else c))}
            for m, c in poly.items() if c]


def show_sym(md, d):
    return [{"fields": md.describe(m), "coefficient": str(v)} for m, v in d.items() if v != 0]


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
    edges = {e: MC.edge_space(md, e) for e in (1, 2, 3)}
    DG = {key: {e: S.derivation(md.lifted(E.DATA, key, [f"k{e}", f"-k{e}"])[0], 1) for e in (1, 2, 3)} for key in keys}
    base = {"k1": cfg["X"], "-k1": rev(cfg["X"]), "-k3": cfg["Y"], "k3": rev(cfg["Y"]),
            "p1": cfg["p1"], "-p1": rev(cfg["p1"]), "p2": cfg["p2"], "-p2": rev(cfg["p2"]),
            "-p0": cfg["m0"], "p0": rev(cfg["m0"])}
    md.colour.update(base)
    EXT2, EXT1 = ["p1", "p2"], ["-p0"]
    tri = {(key, m): {} for key in keys for m in (1, 2, 3)}
    nonzero_k2 = []
    for c, d in itertools.product(range(N), repeat=2):
        md.colour.update({"k2": (c, d), "-k2": (d, c)})
        I1 = E.vertex(md, ["-k1", "k2", "p1"], SECTORS)
        I2 = E.vertex(md, ["-k2", "k3", "p2"], SECTORS)
        if not I1 or not I2:
            continue
        nonzero_k2.append((c, d))
        for key in keys:
            parts = MK.triangle(md, edges, DG[key], O, I1, I2)
            for m in (1, 2, 3):
                tri[key, m] = S.add(tri[key, m], S.scale(-1, E.keep_external(md, parts[m], EXT2)))
        print("k2 colour", (c, d), {f"{k}{m}": len(v) for (k, m), v in tri.items()}, round(time.time() - t0, 1), flush=True)
    # bubbles
    Q4 = E.quartic(md, ["-k1", "k3", "p1", "p2"], SECTORS)
    I0 = E.vertex(md, ["-k1", "k3", "-p0"], SECTORS)
    bub = {(tag, key, m): {} for tag in ("Q", "B1") for key in keys for m in ("1", "3")}
    for tag, Vx, ext in (("Q", Q4, EXT2), ("B1", I0, EXT1)):
        if not Vx:
            continue
        for key in keys:
            for m, o in (("1", "k3"), ("3", "k1")):
                cq = E.propagate(md, o, key, E.cut(md, "k" + m, Vx, O))
                bub[tag, key, m] = S.add(bub[tag, key, m], E.keep_external(md, cq, ext))
    table = MK.IntegralTable()
    bint = E.Integrator([[0, 0, 0, 0], [x + y for x, y in zip(BS, CS)]])
    proj = QP.projector(md)
    res = {"pair": [X, Y], "config": cfgname, "colours": {k: list(v) for k, v in cfg.items() if k != "N"}, "N": N,
           "odd_source_eta": odd, "sectors": list(SECTORS), "nonzero_internal_colours": nonzero_k2,
           "units": "coefficient of 1/(16 pi^2); outputs E(p1) adjacent to X (momentum b), E'(p2) adjacent to Y "
                    "(momentum c); contributions to s_1(single attachment); odd O: s_1(O) = -(eta coefficient)",
           "numerator_terms": {f"T{k}{m}": len(v) for (k, m), v in tri.items()} |
                              {f"{t}{k}{m}": len(v) for (t, k, m), v in bub.items()},
           "gauges": {}}
    for key in keys:
        rats, logs, pows = {}, {}, {}
        for m in (1, 2, 3):
            for mono, coef in tri[key, m].items():
                r, l = table.integrate(coef, m)
                rats[mono] = rats.get(mono, Exact()) + r
                logs[mono] = logs.get(mono, Exact()) + l
                pows[mono] = pows.get(mono, Exact()) + table.integrate_divergence(coef, m)
        rats, logs, pows = S.clean(rats), S.clean(logs), S.clean(pows)
        bfin, bdiv = {}, {}
        for tag in ("Q", "B1"):
            fin_t, div_t = {}, {}
            for m, cidx in (("1", 1), ("3", 2)):
                for mono, v in E.integrate_poly(S, bub[tag, key, m], lambda x: bint.cut_fin(x, cidx)).items():
                    fin_t[mono] = sp.expand(fin_t.get(mono, 0) + v)
                for mono, v in E.integrate_poly(S, bub[tag, key, m], lambda x: bint.cut_div(x, cidx)).items():
                    div_t[mono] = sp.expand(div_t.get(mono, 0) + v)
            bfin[tag] = {m: v for m, v in fin_t.items() if v != 0}
            bdiv[tag] = {m: v for m, v in div_t.items() if v != 0}
        res["gauges"][key] = {
            "triangle_raw": {"rational": show(md, rats), "log(3/2)": show(md, logs), "1/eps": show(md, pows)},
            "triangle_class": {"rational": show(md, S.clean(proj(rats))), "log(3/2)": show(md, S.clean(proj(logs)))},
            "quartic_bubble_cut_finite": show_sym(md, bfin["Q"]), "quartic_bubble_cut_1/eps": show_sym(md, bdiv["Q"]),
            "2to1_bubble_cut_finite": show_sym(md, bfin["B1"]), "2to1_bubble_cut_1/eps": show_sym(md, bdiv["B1"]),
        }
    res["seconds"] = round(time.time() - t0, 1)
    return res


if __name__ == "__main__":
    X, Y, cfg = sys.argv[1], sys.argv[2], sys.argv[3]
    r = run(X, Y, cfg)
    path = HERE / "out" / f"kern_{X}_{Y}_{cfg}.json"
    path.write_text(json.dumps(r, indent=1) + "\n")
    print(path.name, r["seconds"], r["numerator_terms"])
    for key, g in r["gauges"].items():
        print(key, "raw", len(g["triangle_raw"]["rational"]), "log", len(g["triangle_raw"]["log(3/2)"]),
              "1/eps", len(g["triangle_raw"]["1/eps"]), "class", json.dumps(g["triangle_class"]["rational"])[:600],
              "Q", len(g["quartic_bubble_cut_finite"]), "B1", len(g["2to1_bubble_cut_finite"]))
