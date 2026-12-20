"""Bulk and varied-source Ward identities before contracting any gauge indices."""

from collections import defaultdict
from itertools import product, permutations
import sympy as sp
from interactions import loops, V
from cycle import coeffs

GAMMA = tuple(V.CV.C4 * g for g in V.CV.GAMMA)
LEFT = V.CV.L_MINUS
assert LEFT == 1 and GAMMA[0][LEFT, 3] == 1


def r(g, i, j):
    return ("r", "P", g, i, j)


def network(
    first, second, last, *, trace, transpose=False, reverse=False, root="source"
):
    """Matrix product first.last.second. For reverse use first.second.last."""
    words = (
        [first, second]
        if not last
        else [first, second, last]
        if reverse
        else [first, last, second]
    )
    names = ["x" + str(j) for j in range(len(words) if trace else len(words) - 1)]
    vertices = names + [names[0]] if trace else ["C", *names, "A"]
    candidates = []
    for perm in permutations(names):
        sub = dict(zip(names, perm, strict=True))
        nodes = [sub.get(k, k) for k in vertices]
        fac = []
        for i, g in enumerate(words):
            a, b = nodes[i : i + 2]
            if g == last and transpose:
                a, b = b, a
            fac.append(r(g, a, b))
        candidates.append(tuple(sorted(fac)))
    return min(candidates), (("A", "C"),) if trace and root == "source" else ()


def amplitude(root, graph):
    bulk = root == "bulk"
    fields = ("L", "L") if bulk else ("SbP", "L")
    seq = ["Y2_P"]
    start = "Y1_P" if bulk else "J"
    order = 1 if bulk else 2
    if graph == "D":
        if bulk:
            start = "DeltaB"
            seq += ["Y1_P"]
        else:
            seq += ["DeltaB"]
        fields += ("c",)
        order += 1
    elif graph != "G2":
        seq += [graph]
        fields += ("V",)
        order += 1
    a = loops(start, seq, fields, order, linear=graph in ("G2", "D"))
    assert all(k[2] <= 1 for k in a)
    return a


def predicted(root, graph):
    out = [defaultdict(int), defaultdict(int)]
    bulk = root == "bulk"
    for left in range(2) if bulk else [LEFT]:
        for right, mu in product((2, 3), range(4)):
            g = GAMMA[mu][left, right]
            if not g:
                continue
            for swapped in (False, True) if bulk else (False,):
                f = ("D" if swapped else "C") if bulk else "B"
                s = "C" if swapped else "D"
                axes = (
                    (right, left)
                    if swapped
                    else ((left, right) if bulk else (0, right))
                )
                sign = -1 if swapped else 1
                for trace in (True,) if bulk else (False, True):
                    spectator = (
                        (1 if graph != "D" and not swapped else -1)
                        if bulk
                        else int(not trace)
                    )
                    tag = 0, spectator

                    def word(last="E", transpose=False, reverse=False):
                        return network(
                            f,
                            s,
                            last,
                            trace=trace,
                            transpose=transpose,
                            reverse=reverse,
                            root=root,
                        )

                    if graph == "G2":
                        out[0][tag, word(None), axes, (int(not swapped), mu)] -= (
                            sign * sp.I * g
                        )
                    elif graph == "D":
                        for tr in (False, True):
                            for leg in (0, 1) if bulk else (2,):
                                out[1][
                                    tag, word(transpose=tr), (*axes, 0), (leg, mu)
                                ] += sign * sp.I * g * (1 if bulk else -1)
                    elif graph == "Pg_P":
                        out[0][tag, word(), (*axes, mu), ()] -= sign * g
                        out[1][tag, word(transpose=True), (*axes, mu), ()] -= sign * g
                    else:
                        assert graph == "sg_P"
                        out[0][tag, word(reverse=True), (*axes, mu), ()] += sign * g
    return out


def counterterms(report=False):
    """Divide the actual BRST defects by the longitudinal derivative, including the odd-source sign."""
    terms = {}
    for root in ("bulk", "source"):
        for graph in ("G2", "Pg_P", "sg_P", "D"):
            a = amplitude(root, graph)
            ref = predicted(root, graph)
            counts = []
            for p in (0, 1):
                w = coeffs(a, p)
                assert w == ref[p], (
                    root,
                    graph,
                    p,
                    list(set(w.items()) ^ set(ref[p].items()))[:3],
                )
                counts.append(len(w))
            if report:
                print(root, graph, "pole and finite entries", *counts)
            if graph != "D":
                continue
            tmp = defaultdict(int)
            for (tag, ck, axes, mom), v in w.items():
                if root == "bulk":
                    if axes != (LEFT, 3, 0) or mom != (0, 0):
                        continue
                    net = tuple(
                        (a, b, "B" if g == "C" else g, i, j) for a, b, g, i, j in ck[0]
                    )
                    tmp[tuple(sorted(net)), (("A", "C"),)] += -sp.I * v
                else:
                    if axes != (0, 3, 0) or mom != (2, 0):
                        continue
                    tmp[ck] += sp.I * v
            terms[root] = dict(tmp)
    return terms


if __name__ == "__main__":
    for root, d in counterterms(True).items():
        for net, w in sorted(d.items()):
            print(root, net, w)
