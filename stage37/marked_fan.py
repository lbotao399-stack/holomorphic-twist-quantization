"""Contract the eight marked fan graphs using the manuscript's component vertices.

Each contraction tests the two half-edge species before multiplying their
coefficients. Kernels, colour routing, external projector and Grassmann
ordering are taken from the unmodified stage 31 and 36 engines.
"""
from functools import lru_cache
from pathlib import Path
import json
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage36/ch7_1"))
import scan_marked as SM

GR, ML = SM.GR, SM.ML
NP = GR.MC.NP
one = GR.Exact.const(1)


def sparse_sum(graph, operator, ops):
    """Graded Wick evaluation in precisely the vertex and edge order of Graph."""
    md = graph.md
    par = md.S.par

    @lru_cache(None)
    def pair(lab, a, b):
        value = ops[lab]({(a, b): one}).get(())
        return value.sym() if value else 0

    pool = {m: v.sym() for m, v in operator.items()}
    external_modes = {md.idx["p1"], md.idx["p2"]}
    for v in graph.order:
        terms = [(m, c.sym()) for m, c in graph.V[v].items()
                 if all(g % NP == GR.QP.LETTER_REP["b"]
                        for g in m if g // NP in external_modes)]
        todo = [(lab, {md.idx[lab], md.idx["-" + lab]}) for lab in graph.after[v]]
        new = {}
        for m, coeff in pool.items():
            for n, vertex in terms:
                sign, merged = md.S.mmul(m, n)
                factors = []
                for lab, modes in todo:
                    i, j = [k for k, g in enumerate(merged) if g // NP in modes]
                    a, b = merged[i], merged[j]
                    weight = pair(lab, a, b)
                    if not weight:
                        break
                    flips = (par[a] * sum(par[g] for g in merged[:i]) +
                             par[b] * sum(par[g] for g in merged[:j] if g != a))
                    sign *= (-1) ** flips
                    factors.append(weight)
                    merged = merged[:i] + merged[i+1:j] + merged[j+1:]
                else:
                    new.setdefault(merged, []).append(sign * coeff * vertex * sp.prod(factors))
        pool = {m: sp.factor(sum(vals)) for m, vals in new.items()}
        pool = {m: c for m, c in pool.items() if c != 0}
    return sp.factor(sum(pool.values()))


def graphs(p1, p2, loop, seg=1):
    G, emb = GR.all_diagrams()[0]
    gr = GR.Graph(G, emb, dict(zip(("X0", "X1"), loop)), p1, p2, keys=())
    md = gr.md
    keys = ML.install(seg, SM.T, "marked_fan_")
    edges = {}
    for lab in gr.labels:
        E = gr.E[lab]
        d, r, p = [ML.derivation(md, key, lab, parity)
                   for key, parity in zip(keys, (1, 1, 0))]
        edges[lab] = {"P": ML.op_P(md, E, d), "R": ML.op_P(md, E, r),
                      "Pp": ML.op_Pprime(md, E, p), "cut": ML.op_cut(md, E)}
    seq = SM.application_order(gr)
    O, _ = gr.operator(("b", "b", "b"))
    rows = {}
    for c, m in [(c, m) for c in gr.labels[:3] for m in gr.labels[3:]] + [(m, None) for m in gr.labels[3:]]:
        ops = {lab: edges[lab]["P"] for lab in gr.labels}
        if m is None:
            ops[c] = edges[c]["R"]
            sign = -1
        else:
            ops[c] = edges[c]["cut"]
            ops[m] = edges[m]["Pp"]
            sign = (-1) ** (seq.index(m) < seq.index(c))
        key = c + "/" + (m or "R")
        rows[key] = sign * sparse_sum(gr, O, ops)
        print(key, "contracted", flush=True)
    return rows


def main():
    base = SM.ring.BASE
    point = sys.argv[1] if len(sys.argv) > 1 else "symbolic"
    if point == "replay":
        p1, p2, loop = SM.point_data("planeD")
        rows = graphs(p1, p2, loop)
        expected = {}
        for line in (SM.HERE / "out/scan_d0bbb_d0_seg1_planeD.jsonl").read_text().splitlines():
            entry = json.loads(line)
            label = entry["cut"] + "/" + (entry["marked"] or "R")
            if entry["class"]:
                expected[label] = sp.sympify(entry["class"]["b b"])
        assert set(rows) == set(expected)
        assert all(sp.expand(expr.subs(SM.T, sp.Rational(3, 11)) - expected[k]) == 0
                   for k, expr in rows.items())
        print("8/8 exact at the independent stage 36 point")
        return
    p1 = SM.CV.holo(1, 0)
    p2 = SM.CV.holo(0, 1)
    loop = [tuple(a+b for a, b in zip(SM.CV.holo(*base[j:j+2]), SM.antiholo(*base[j+2:j+4])))
            for j in (0, 4)]
    rows = graphs(p1, p2, loop)
    (HERE / "fan_numerators.json").write_text(json.dumps({k: str(v) for k, v in rows.items()}, indent=2)+"\n")


if __name__ == "__main__":
    main()
