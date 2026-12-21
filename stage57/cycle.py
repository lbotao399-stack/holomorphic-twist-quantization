"""Physical Cartesian Taylor coefficients of a marked one-loop cycle.

External legs are kept independent; the insertion absorbs the total momentum.
All products after primitive extraction use Python integers.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from math import prod
from pathlib import Path
import sys
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage56"))
from chiral import V as V, MM, B, loop, branches
from tensor import UNIT, add, freeze, contract
from vertices import MD

# Low two bits encode the phase. Four bits per exponent and component.
K = tuple(1 << (2 + 4 * i) for i in range(4))
EXT = tuple(tuple(1 << (2 + 4 * (4 + 4 * j + i)) for i in range(4)) for j in range(4))
AXES = tuple(1 << (2 + 4 * (20 + i)) for i in range(4))
ENGINE = loop.ENGINE


@cache
def component(mu, momentum):
    sign, vector = momentum
    pieces = [(K[mu], sign)] if sign else []
    for j, c in enumerate(vector):
        if c:
            pieces.append((EXT[j][mu], c))
    return tuple(pieces)


@cache
def vertex(t, left, right, assign, mom):
    axes = [i for i, s in enumerate(t.slots) if s.axis()]
    pos = {s: i for i, s in enumerate(axes)}
    ext = [(leg, pos[s]) for s, leg in assign if s in pos]
    mat = defaultdict(dict)
    for idx, v, im in t.entries:
        assert len(idx) == len(axes) + len(mom)
        i = idx[pos[left]] if left in pos else 0
        j = idx[pos[right]] if right in pos else 0
        head = int(im) + sum(AXES[leg] * idx[p] for leg, p in ext)
        factors = [component(idx[len(axes) + p], m) for p, m in enumerate(mom)]
        for choice in product(*factors):
            add(
                mat[i, j],
                head + sum(key for key, _ in choice),
                v * prod(w for _, w in choice),
            )
    return t.shift, freeze(mat)


@cache
def edge(field, hatted, branch, reverse, momentum):
    if field != "L":
        assert field in ("S", "Sb", "F", "Fb", "D", "c", "cb", "V")
        dim = 4 if field == "V" and not hatted else 1
        coeff = -1 if field in ("F", "Fb", "D", "cb") else 1
        return 0, tuple((i, i, ((0, coeff),)) for i in range(dim))
    mat = defaultdict(dict)
    for i, j in product(range(4), repeat=2):
        u, v = (j, i) if reverse else (i, j)
        if branch:
            z = -1j * MD.G5CI[i, j] * momentum[0]
            if z:
                add(mat[u, v], *UNIT[z])
        else:
            for mu in range(4):
                z = -1j * MD.GCI[mu, i, j]
                if not z:
                    continue
                phase, w = UNIT[z]
                for k, c in component(mu, momentum):
                    add(mat[u, v], k + phase, w * c)
    return 0, freeze(mat)


@cache
def angular(k, r, n):
    if sum(k) + r != 2 * n - 4 or any(v % 2 for v in k) or r % 2:
        return Q(0)
    return Q(prod(B.dfact(x - 1) for x in k), prod(4 + 2 * j for j in range(n - 2)))


@cache
def project(key, n, r, den, arity):
    k = tuple((key // step) % 16 for step in K)
    e = tuple((key // step) % 16 for row in EXT[:arity] for step in row)
    axes = tuple((key // step) % 16 for step in AXES[:arity])
    assert key & 2 == 0
    im = key & 1
    out = []
    if not any(e):
        a = angular(k, r, n)
        if a:
            out.append(((axes, (), im), a))
        # Linear term from each shifted inverse square.
        for j, d in enumerate(den):
            if not d:
                continue
            for mu in range(4):
                v = list(k)
                v[mu] += 1
                a = angular(tuple(v), r, n + 1)
                if a:
                    out.append(((axes, (j, mu), im), -2 * d * a))
    elif sum(e) == 1:
        a = angular(k, r, n)
        if a:
            out.append(((axes, divmod(e.index(1), 4), im), a))
    return tuple(out)


def diagrams(seq, fields, order, can_line=None):
    can_line = MM.can_line if can_line is None else can_line
    target = Counter(fields)
    terms, legs, ext = [], [], []

    def visit(i, previous, remaining, need):
        if i == len(seq):
            if remaining or need:
                return
            if not can_line(previous, terms[0].slots[legs[0][1]]):
                return
            for perm in permutations(range(len(fields))):
                if all(fields[j] == k for j, (_, _, k) in zip(perm, ext, strict=True)):
                    yield (
                        tuple(terms),
                        tuple(legs),
                        {(a, b): p for p, (a, b, k) in zip(perm, ext, strict=True)},
                    )
            return
        for t, pair, slots, names in loop.variants(seq[i]):
            if t.order > remaining or (
                i and not can_line(previous, t.slots[pair[0]])
            ):
                continue
            if any(k not in need for k in names):
                continue
            req = Counter(names)
            if not req <= need:
                continue
            terms.append(t)
            legs.append(pair)
            ext.extend((i, j, k) for j, k in zip(slots, names, strict=True))
            yield from visit(
                i + 1, t.slots[pair[int(i != 0)]], remaining - t.order, need - req
            )
            del ext[len(ext) - len(slots) :]
            legs.pop()
            terms.pop()

    if len(seq) > 1 and order >= 0:
        yield from visit(0, None, order, target)


def routing(terms, legs, assign, n, linear):
    pairs = []
    for i, pair in enumerate(legs):
        a = i, pair[int(i != 0)]
        b = (i + 1, legs[i + 1][0]) if i + 1 < len(terms) else (0, legs[0][1])
        pairs.append(tuple(sorted((a, b))))
    order = [p for edge in pairs for p in edge] + sorted(assign, key=assign.get)
    assert len(set(order)) == len(order) == sum(len(t.slots) for t in terms)
    odd = [u for u in order if B.PARITY[terms[u[0]].slots[u[1]].f]]
    sign = (-1) ** sum(x > y for j, x in enumerate(odd) for y in odd[j + 1 :])
    p = [0] * n
    mom = {
        a: (0, tuple(int(linear and j == i) for j in range(n)))
        for a, i in assign.items()
    }
    mom[0, legs[0][0]] = (-1, tuple(p))
    for i in range(1, len(terms)):
        a, b = legs[i]
        mom[i, a] = (1, tuple(p))
        for j in range(len(terms[i].slots)):
            if linear and (i, j) in assign:
                p[assign[i, j]] += 1
        mom[i, b] = (-1, tuple(-u for u in p))
    mom[0, legs[0][1]] = (1, tuple(p))
    inv = [mom[a] for a, b in pairs if ENGINE.den_line(terms[a[0]].slots[a[1]])]
    den = tuple(sum(sk * c[j] for sk, c in inv) for j in range(n))
    return pairs, sign, mom, len(inv), den


def amplitudes(terms, legs, assign, ext, linear, stats, branch_rule):
    arity = len(ext)
    pairs, sign, mom, n, den = routing(terms, legs, assign, arity, linear)
    if n < 2:
        return
    col = ENGINE.colour(terms, pairs, assign, ext)
    if not col:
        return
    csign, ck = col
    sign *= csign
    nodes = {}
    labels = {}

    def glab(i, u):
        return labels.setdefault((i, u), len(labels))

    for i, t in enumerate(terms):
        for j, label in t.hat_mom:
            s = mom[i, j][0]
            if not s:
                return
            sign *= s
            node = ("Kh", i, j, label)
            assert node not in nodes
            nodes[node] = glab(i, label)
    merges = []
    props = []
    for a, b in pairs:
        u = terms[a[0]].slots[a[1]]
        v = terms[b[0]].slots[b[1]]
        if u.f == "V" and u.hat:
            merges.append((glab(a[0], u.label), glab(b[0], v.label)))
        props.append(branch_rule(u, v))
    vs = []
    for i, t in enumerate(terms):
        a, b = legs[i] if i else legs[0][::-1]
        assigned = tuple(
            (j, assign[i, j]) for j in range(len(t.slots)) if (i, j) in assign
        )
        vs.append(vertex(t, a, b, assigned, tuple(mom[i, j] for j in t.mom_slots)))
    if not all(m for _, m in vs):
        return
    power = sum(t.power for t in terms)
    for br in product(*props):
        stats["branches"] += 1
        words = [(i, [("K",)] if h else []) for i, h in enumerate(br)]
        hatted = ENGINE.hat(
            terms, pairs, words, assign, list(nodes), nodes, merges, glab
        )
        if not hatted:
            continue
        r, hv = hatted
        degree = sum(len(t.mom_slots) for t in terms)
        es = []
        for i, (a, b) in enumerate(pairs):
            u = terms[a[0]].slots[a[1]]
            degree += int(u.f == "L" and not br[i])
            es.append(edge(u.f, u.hat, br[i], i + 1 == len(terms), mom[a]))
        degree_out = degree + r + 4 - 2 * n
        if not 0 <= degree_out <= int(linear):
            continue
        shift, tr = contract(vs, es, degree)
        if not tr:
            continue
        for key, z in tr.items():
            for index, w in project(key, n, r, den, arity):
                assert bool(index[1]) == bool(degree_out)
                for p, h in hv.items():
                    if h:
                        yield (
                            ck,
                            p,
                            power % 2,
                            index,
                            w * Q(sign * h * z, 1 << (1 + shift)) * (2 ** (power // 2)),
                        )


def run(root, seq, ext, order, stats, linear=False, branch_rule=branches, tagger=None):
    fields = tuple(f for f, _, _ in ext)
    assert len(fields) <= 4 and all(k == j for j, (_, k, _) in enumerate(ext))
    rest = order - sum(v.order for v in seq)
    out = defaultdict(Q)
    for terms, legs, assign in diagrams([root, *seq], fields, rest):
        stats["wick"] += 1
        tag = tagger(terms, legs, assign) if tagger else ()
        for ck, p, e, (axes, mom, im), v in amplitudes(
            terms, legs, assign, ext, linear, stats, branch_rule
        ):
            stats["contributions"] += 1
            out[tag, ck, p, e, axes, mom, im] += v
    return {k: v for k, v in out.items() if v}


def coeffs(d, p=1):
    out = defaultdict(int)
    for (tag, ck, h, e, axes, mom, im), v in d.items():
        if h == p:
            out[tag, ck, axes, mom] += sp.S(-2) ** p * sp.I**im * sp.sqrt(2) ** e * v
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v)}
