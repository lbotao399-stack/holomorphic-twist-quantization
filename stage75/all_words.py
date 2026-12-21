"""Joint sparse contraction of the Stage 31 planar placements.

The state retains the full list of open half-edge fields and the two
locations chosen for the cut and one-form line. Equal locations mean R.
"""

from collections import defaultdict
from pathlib import Path
from itertools import product
import sys
import json

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "stage74"))
from vertices import GR, graph, kernels, NP  # noqa: E402


class Step:
    def __init__(self, gr, edge, v):
        self.gr = gr
        self.edge = edge
        self.space = gr.md.S
        self.links = []
        self.rows = defaultdict(list)
        for lab in gr.after[v]:
            modes = {gr.md.idx[lab], gr.md.idx["-" + lab]}
            (j,) = modes & {gr.md.idx[m] for m in gr.md.vertex_modes(v)}
            (i,) = modes - {j}
            self.links.append((lab, i, j))
        for n, cf in gr.V[v].items():
            by_mode = {a // NP: a for a in n}
            self.rows[tuple(by_mode[j] for lab, i, j in self.links)].append(
                (n, cf.sym())
            )
        self.allowed = [set(col) for col in zip(*self.rows)]
        self.transitions = {}

    def choices(self, m):
        if not self.rows:
            return ()
        seen = {a // NP: a for a in m}
        ins = tuple(seen[i] for lab, i, j in self.links)
        if ins in self.transitions:
            return self.transitions[ins]
        choices = []
        for pos, ((lab, i, j), x) in enumerate(zip(self.links, ins)):
            options = []
            for y in self.allowed[pos]:
                a, b = sorted((x, y))
                if weights := self.edge(lab, a, b):
                    options.append((y, weights))
            choices.append(options)
        turns = []
        for config in product(*choices):
            ys = tuple(c[0] for c in config)
            if ys not in self.rows:
                continue
            for types in product(*(c[1] for c in config)):
                c, mk, fac = None, None, sp.S.One
                for (lab, i, j), (kind, cf) in zip(self.links, types):
                    if kind in (1, 3):
                        if c is not None:
                            break
                        c = lab
                        if mk is not None or kind == 3:
                            fac = -fac
                    if kind in (2, 3):
                        if mk is not None:
                            break
                        mk = lab
                    fac *= cf
                else:
                    turns.append((c, mk, fac, self.rows[ys]))
        self.transitions[ins] = turns
        return turns

    def apply(self, pool):
        out = defaultdict(lambda: defaultdict(list))
        par = self.space.par
        for before, prior in pool.items():
            for new_cut, new_mark, weight, items in self.choices(before):
                options = []
                for (old_cut, old_mark), v in prior.items():
                    if (new_cut and old_cut) or (new_mark and old_mark):
                        continue
                    sign = -1 if (old_mark and new_cut) else 1
                    options.append(
                        ((new_cut or old_cut, new_mark or old_mark), sign * v)
                    )
                if not options:
                    continue
                for term, vertex in items:
                    s, remaining = self.space.mmul(before, term)
                    for _, a, b in self.links:
                        i, j = [k for k, x in enumerate(remaining) if x // NP in (a, b)]
                        x, y = remaining[i], remaining[j]
                        flips = par[x] * sum(par[p] for p in remaining[:i])
                        flips += par[y] * (sum(par[p] for p in remaining[:j]) - par[x])
                        s *= (-1) ** flips
                        remaining = (
                            remaining[:i] + remaining[i + 1 : j] + remaining[j + 1 :]
                        )
                    factor = s * vertex * weight
                    for position, v in options:
                        out[remaining][position].append(v * factor)
        result = {}
        for remaining, values in out.items():
            d = {
                slots: w
                for slots, terms in values.items()
                if (w := sp.expand(sum(terms))) != 0
            }
            if d:
                result[remaining] = d
        return result


def contract(gr, seg, words):
    edge = kernels(gr, seg)
    steps = [Step(gr, edge, v) for v in gr.order]
    fields = {v: k for k, v in GR.QP.LETTER_REP.items()}
    norm = GR.QDA.QA.OUT_NORM
    for word in words:
        op, odd = gr.operator(word)
        pool = {m: {(None, None): c.sym()} for m, c in op.items()}
        for step in steps:
            pool = step.apply(pool)
            if not pool:
                break
        result = defaultdict(int)
        for rem, values in pool.items():
            assert len(rem) == 3 + int(odd)
            ext = {a // NP: a for a in rem}
            u, v = (fields[ext[gr.md.idx[p]] % NP] for p in ("p1", "p2"))
            for (c, m), coeff in values.items():
                if c is None:
                    continue
                k = (u + " " + v, c + "/" + ("R" if c == m else m or "S"))
                result[k] += coeff * norm[u] * norm[v]
        yield (
            word,
            {k: w for k, v in sorted(result.items()) if (w := sp.expand(v)) != 0},
        )


def run(indices, segments, folder, short=False):
    for index in indices:
        gr = graph(index)
        for seg in segments:
            data = {}
            words = (
                [("b", "b", "b"), ("c", "b", "b"), ("g", "b", "be")]
                if short
                else list(product(GR.LET, repeat=3))
            )
            for word, d in contract(gr, seg, words):
                name = " ".join(word)
                data[name] = {k + "|" + lab: str(v) for (k, lab), v in d.items()}
                nonzero = [(k, v) for k, v in d if not v.endswith("/S")]
                if d:
                    print(
                        index,
                        seg,
                        name,
                        len(d),
                        len(nonzero),
                        sorted(set(k for k, v in nonzero)),
                        flush=True,
                    )
            dest = folder / f"graph{index}_{seg}.json"
            dest.write_text(json.dumps(data, indent=1) + "\n")
            print(index, seg, "saved", len(data), flush=True)


if __name__ == "__main__":
    run(
        [int(i) for i in sys.argv[1].split(",")],
        [int(i) for i in sys.argv[2].split(",")],
        Path(sys.argv[3]),
        "--short" in sys.argv,
    )
