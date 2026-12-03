"""External momentum degree of finite bulk cuts from allowed field chains."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import json
import numpy as np
from marked_bulk import cp, sm, modes

HERE = Path(__file__).resolve().parent
# All supported degrees are small integers. -inf denotes an absent field pairing.
empty = -np.inf
identity = np.full((cp.NP, cp.NP), empty)
np.fill_diagonal(identity, 0)


def compose(a, b):
    return (a[:, :, None] + b[None, :, :]).max(axis=1)


def degree(value):
    return max(sum(power[:12]) for part in (value.a, value.b) for power in part.t)


def matrix(entries):
    result = np.full_like(identity, empty)
    for i, j, power in entries:
        result[i, j] = max(result[i, j], power)
    return result


class BulkDegrees:
    def __init__(self, segment):
        z = (0,) * 4
        p = tuple(cp.ring.BASE[4:8])
        colours = {"k0": (0, 4), "k1": (1, 4), "p": (0, 1), "r": (1, 2)}
        model = modes({"k0": z, "k1": p}, {"p": p, "r": z}, colours)
        four = modes({"k0": z, "k1": p}, {"p": p, "r": z}, colours | {"k1": (2, 4)})
        def fields(md, vertex):
            for monomial, value in vertex.items():
                slots = {md.modes[h // cp.NP]: h % cp.NP for h in monomial}
                yield slots["-k0"], slots["k1"], degree(value)
        cubic = matrix(fields(model, model.vertex(("-k0", "k1", "p"))))
        quartic = matrix(fields(four, four.quartic(("-k0", "k1", "p", "r"))))
        # The source's quartic vertex contains no derivatives.
        assert max(quartic[quartic != empty]) == 0
        edge = model.edge("k0")
        keys = sm.ML.install(segment, sm.T, "bulk_degree_")
        d, r, m = [sm.ML.derivation(model, k, "k0", parity) for k, parity in zip(keys, (1, 1, 0))]
        props = {"P": sm.ML.op_P(model, edge, d), "K": sm.ML.op_cut(model, edge),
                 "R": sm.ML.op_P(model, edge, r), "M": sm.ML.op_Pprime(model, edge, m)}
        def pairs(apply):
            for i, j in product(range(cp.NP), repeat=2):
                pair = tuple(sorted((model.idx["k0"] * cp.NP+i, model.idx["-k0"] * cp.NP+j)))
                value = apply({pair: cp.Exact.const(1)}).get(())
                if value:
                    yield i, j, degree(value)
        self.prop = {k: matrix(pairs(op)) for k, op in props.items()}
        self.step = {(k, arity): compose(prop, vertex)
                     for k, prop in self.prop.items() for arity, vertex in ((1, cubic), (2, quartic))}

    def bound(self, parts, cut, mark):
        mat = identity
        for i, n in enumerate(parts):
            k = "R" if i == cut == mark else "K" if i == cut else "M" if i == mark else "P"
            mat = compose(mat, self.step[k, n])
        maximum = mat.diagonal().max()
        return None if maximum == empty else int(maximum) - 2*(len(parts)-3+(mark is not None))

    def all_lengths(self):
        # Add half the number of external legs and subtract two proper-time powers at each step.
        weighted = {k: np.maximum(self.step[k, 1]-1.5, self.step[k, 2]-1) for k in ("P","R","M","K")}
        paths = np.maximum(identity, weighted["P"])
        for i in range(cp.NP):
            paths = np.maximum(paths, paths[:, i, None] + paths[i, None, :])
        assert max(paths.diagonal()) == 0, "positive degree cycle"
        assert np.array_equal(compose(paths, paths), paths)
        ordinary = compose(weighted["K"], paths)
        boundary = compose(weighted["R"], paths)
        distinct = compose(compose(ordinary, weighted["M"]), paths)
        return int(2*(ordinary.diagonal().max()+6)), int(2*(max(boundary.diagonal().max(), distinct.diagonal().max())+4))


def families(legs):
    names = tuple(f"p{i+1}" for i in range(legs))
    # Each cyclic composition of the ordered boundary, with its labelled external momenta.
    for n in range((legs+1)//2, legs+1):
        for starts in combinations(range(legs), n):
            blocks = tuple(tuple(names[(i+k)%legs] for k in range((j-i)%legs))
                           for i,j in zip(starts, starts[1:]+starts[:1]))
            if all(len(block) in (1,2) for block in blocks):
                yield blocks


def main():
    records = []
    for seg in (1, 2):
        tables = BulkDegrees(seg)
        max_ordinary, max_marked = tables.all_lengths()
        for n in range(4, max(max_ordinary, max_marked)+1):
            for blocks in families(n):
                parts = tuple(map(len, blocks))
                entries = [[c, m, tables.bound(parts,c,m)]
                           for c in range(len(blocks)) for m in [None,*range(len(blocks))]]
                records.append(dict(segment=seg, legs=n, groups=blocks, bounds=entries))
            print(seg, n, Counter(('ordinary' if m is None else 'marked', v)
                                 for r in records if (r['segment'],r.get('legs'))==(seg,n)
                                 for _,m,v in r['bounds']), flush=True)
        print(seg, 'twice the degree plus external legs at most', max_ordinary, max_marked, flush=True)
        records.append(dict(segment=seg, all_lengths=dict(ordinary=max_ordinary,marked=max_marked)))
    (HERE/'bulk_degrees.json').write_text(json.dumps(records,separators=(',',':'))+'\n')


if __name__ == "__main__":
    main()
