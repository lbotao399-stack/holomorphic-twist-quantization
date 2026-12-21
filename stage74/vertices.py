"""All markings of each planar diagram in the Stage 31 component engine.

The matrix element for every half-edge pair is extracted from Stage 36.
Expand the ordered product at fixed vertex modes, retaining all four
possible kernels on a line until the line ends have met.
"""

from collections import defaultdict
from functools import cache
from pathlib import Path
from itertools import product
import json
import sys
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "stage36/ch7_1"))
import scan_marked as SM  # noqa: E402

GR, ML = SM.GR, SM.ML
NP = GR.MC.NP
one = GR.Exact.const(1)
g = sp.Symbol("g")


def graph(index):
    G, embedding = GR.all_diagrams()[index]
    p1, p2 = SM.CV.holo(1, 0), SM.CV.holo(0, 1)
    base = SM.ring.BASE
    ks = [
        tuple(
            a + b
            for a, b in zip(
                SM.CV.holo(*base[j : j + 2]), SM.antiholo(*base[j + 2 : j + 4])
            )
        )
        for j in (0, 4)
    ]
    pres = dict(zip(SM.free_pair(G, "plane"), ks))
    return GR.Graph(G, embedding, pres, p1, p2, keys=())


def kernels(graph, segment):
    keys = ML.install(segment, SM.T, "transport_")
    tables = {}
    for line in graph.labels:
        edge = graph.E[line]
        d, r, p = [
            ML.derivation(graph.md, key, line, parity)
            for key, parity in zip(keys, (1, 1, 0))
        ]
        tables[line] = (
            ML.op_P(graph.md, edge, d),
            ML.op_cut(graph.md, edge),
            ML.op_Pprime(graph.md, edge, p),
            ML.op_P(graph.md, edge, r),
        )

    @cache
    def weight(line, a, b):
        return tuple(
            (i, v.sym())
            for i, op in enumerate(tables[line])
            if (v := op({(a, b): one}).get(()))
        )

    return weight


def contract(graph, segment):
    """Returns the coefficients of the two marked line types in application order."""
    md = graph.md
    ext = {md.idx["p1"], md.idx["p2"]}
    b = GR.QP.LETTER_REP["b"]
    edge = kernels(graph, segment)
    operator, odd = graph.operator(("b",) * 3)
    assert not odd
    # State (cut, prime). A marked boundary occupies both positions.
    pool = {m: {(None, None): w.sym()} for m, w in operator.items()}
    par = md.S.par
    for v in graph.order:
        rows = [
            (n, cv.sym())
            for n, cv in graph.V[v].items()
            if all(a % NP == b for a in n if a // NP in ext)
        ]
        active = [(lab, {md.idx[lab], md.idx["-" + lab]}) for lab in graph.after[v]]
        new = defaultdict(lambda: defaultdict(list))
        for m, prior in pool.items():
            for n, vertex in rows:
                merged = md.S.mmul(m, n)
                if merged is None:
                    continue
                sign, words = merged
                lines = []
                for lab, modes in active:
                    i, j = [k for k, a in enumerate(words) if a // NP in modes]
                    a, d = words[i], words[j]
                    weights = edge(lab, a, d)
                    if not weights:
                        break
                    flips = par[a] * sum(par[h] for h in words[:i])
                    flips += par[d] * (sum(par[h] for h in words[:j]) - par[a])
                    sign *= (-1) ** flips
                    lines.append(weights)
                    words = words[:i] + words[i + 1 : j] + words[j + 1 :]
                else:
                    for (c, p), initial in prior.items():
                        for choices in product(*lines):
                            cut, prime, local = c, p, sign
                            for (lab, _), (kind, coefficient) in zip(active, choices):
                                if kind in (1, 3):
                                    if cut is not None:
                                        break
                                    cut = lab
                                    if prime is not None or kind == 3:
                                        local *= -1
                                if kind in (2, 3):
                                    if prime is not None:
                                        break
                                    prime = lab
                                local *= coefficient
                            else:
                                new[words][(cut, prime)].append(
                                    initial * vertex * local
                                )
        pool = {}
        for words, values in new.items():
            clean = {k: w for k, t in values.items() if (w := sp.expand(sum(t))) != 0}
            if clean:
                pool[words] = clean
    result = defaultdict(int)
    for words, values in pool.items():
        assert len(words) == 3
        for (cut, prime), w in values.items():
            if cut is None or prime is None:
                continue
            result[cut + "/" + ("R" if cut == prime else prime)] += graph.sign * w
    return {k: w for k, a in sorted(result.items()) if (w := sp.expand(a)) != 0}


def main(write=False):
    census = 0
    for index in range(len(GR.all_diagrams())):
        gr = graph(index)
        for seg in (1, 2):
            d = contract(gr, seg)
            print(index, seg, len(gr.labels) ** 2, len(d), flush=True)
            census += len(gr.labels) ** 2
            if index == 0 and seg == 1:
                assert len(d) == 8
                file = HERE / "symbols.json"
                vals = {
                    k: sp.cancel(v / (sp.I * g**3 * (SM.T - 1))) for k, v in d.items()
                }
                for v in vals.values():
                    assert not v.has(SM.T, g)
                    assert all(
                        sum(m) == 1
                        for m, c in sp.Poly(
                            v, *SM.ring.BASE[2:4], *SM.ring.BASE[6:8]
                        ).terms()
                    )
                if write:
                    file.write_text(
                        json.dumps({k: str(v) for k, v in vals.items()}, indent=2)
                        + "\n"
                    )
                assert vals == {
                    k: sp.sympify(v) for k, v in json.loads(file.read_text()).items()
                }
            else:
                assert not d, str(d)[:300]
    print("all placements", census, flush=True)


if __name__ == "__main__":
    main("--write" in sys.argv)
