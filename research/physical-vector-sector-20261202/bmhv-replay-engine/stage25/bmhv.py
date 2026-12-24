#!/usr/bin/env python3
"""Stage 25: one-loop BMHV engine for local parts of 1PI graphs with insertions.

Model of the BMHV Dirac algebra in d = 4 + n:  spinors C^4 (x) S_hat,  gammabar^mu = gamma^mu (x) 1,
gammahat^m = gamma5 (x) Gamma^m,  C_d = C (x) C_hat  (C_hat symmetric, C_hat Gamma C_hat^-1 = -Gamma^T, formal).
The four-dimensional factor is explicit (numerical 4x4 matrices, explicit component indices); the hat factor is formal:
every fermion bilinear and every fermion line carries a word in the Gamma^m (letters = hat indices), and words are
evaluated only after all hat indices are contracted, as polynomials in n (normalized traces; Clifford s = -1).

A graph is a ring: insertion X at position 0, vertices v_1..v_L, lines X.out -> v_1.in -> v_1.out -> ... -> v_L.out -> X.in.
Every Wick contraction is generated with its Grassmann sign; the double counting by orientation is removed by 1/2.

UV part: propagators are Taylor expanded in the external momenta; the k integral keeps the log-divergent terms,
    int d^dk/(2pi)^d (k^2)^j / (k^2)^(j+2)  ->  1/(16 pi^2 eps),
with the d-dimensional isotropic average (bar and hat components of k), denominators at d = 4.
Each graph gives R(n)/(16 pi^2 eps); with n = d - 4 = -2 eps the local finite part of an evanescent insertion is
-2 R_1/(16 pi^2), R_1 = coefficient of n.  R_0 is the ordinary 1/eps pole.
"""
import itertools
from collections import defaultdict
import numpy as np

S_CLIFF = -1
NC = 4                       # explicit 4-dim components


# ----------------------------------------------------------------------------------------------- hat Clifford values
def matchings(items):
    """all perfect matchings of a list, with crossing sign relative to the list order"""
    if not items:
        yield [], 1
        return
    a = items[0]
    for j in range(1, len(items)):
        b = items[j]
        rest = items[1:j] + items[j + 1:]
        sign = (-1) ** (j - 1)
        for m, s in matchings(rest):
            yield [(a, b)] + m, s * sign


def poly_add(p, q, c=1):
    r = dict(p)
    for k, v in q.items():
        r[k] = r.get(k, 0) + c * v
    return {k: v for k, v in r.items() if v != 0}


def hat_value(words, open_flags, label_edges, kpair_edges):
    """words: list of lists of node ids (Clifford words, order = product order); open_flags[w]: word is an open chain
    (ends on 4-dim spinors) rather than a closed trace (recorded, not used: both are reduced to their metric part).
    label_edges, kpair_edges: lists of node pairs; every node has degree 2 after the word matchings are added.
    Returns {power of n: coefficient}."""
    word_of = {}
    for w, nodes in enumerate(words):
        for x in nodes:
            word_of[x] = w
    base = defaultdict(list)
    for a, b in label_edges + kpair_edges:
        base[a].append(b)
        base[b].append(a)
    total = {}
    per_word = [list(matchings(list(nodes))) for nodes in words]
    for choice in itertools.product(*per_word):
        adj = {x: list(v) for x, v in base.items()}
        sign = 1
        nletters = 0
        for (m, s) in choice:
            sign *= s
            for a, b in m:
                adj.setdefault(a, []).append(b)
                adj.setdefault(b, []).append(a)
                nletters += 2
        # cycles
        seen = set()
        ncyc = 0
        ok = True
        for start in adj:
            if start in seen:
                continue
            # walk the cycle
            cyc = []
            prev, cur = None, start
            while True:
                seen.add(cur)
                cyc.append(cur)
                nb = adj[cur]
                assert len(nb) == 2, (cur, nb)
                nxt = nb[0] if nb[0] != prev else nb[1]
                if nb[0] == nb[1]:
                    nxt = nb[0]
                prev, cur = cur, nxt
                if cur == start:
                    break
            ncyc += 1
            # BMHV LIM: a Clifford word between 4-dim spinors is reduced to its metric (SO(n)-invariant) part, which
            # is the normalized-trace formula used here for every word; the antisymmetric remainders gammahat^[m..]
            # sandwiched between 4-dim spinors are evanescent and dropped.  Cycles may run through several chains.
        if not ok:
            continue
        coef = sign * (S_CLIFF ** (nletters // 2))
        total[ncyc] = total.get(ncyc, 0) + coef
    return {k: v for k, v in total.items() if v != 0}


# ----------------------------------------------------------------------------------------------- polynomial tensors
class PT:
    """sum_key  monomial(key) * array;  key = (m, kexp(4), eexp(4*NE)); monomial = k^kexp e^eexp / (k^2)^m"""
    __slots__ = ("axes", "t")

    def __init__(self, axes, t):
        self.axes = list(axes)
        self.t = t


class Engine:
    def __init__(self, n_ext, emax):
        self.NE = n_ext
        self.EMAX = emax
        self.zero_e = (0,) * (4 * n_ext)
        self.zero_k = (0,) * 4

    def edeg(self, eexp):
        return sum(eexp)

    # -- basic constructors
    def scalar(self, c=1.0):
        return PT([], {(0, self.zero_k, self.zero_e): np.array(c, dtype=complex)})

    def momvec(self, mom, axis):
        """slot momentum p = sk*k + sum_j c_j e_j as a PT with one axis"""
        sk, cs = mom
        t = {}
        for mu in range(4):
            if sk:
                ke = [0] * 4
                ke[mu] = 1
                v = np.zeros(4, dtype=complex)
                v[mu] = sk
                t[(0, tuple(ke), self.zero_e)] = v
            for j, c in enumerate(cs):
                if c:
                    ee = [0] * (4 * self.NE)
                    ee[4 * j + mu] = 1
                    key = (0, self.zero_k, tuple(ee))
                    v = np.zeros(4, dtype=complex)
                    v[mu] = c
                    t[key] = t.get(key, 0) + v
        return PT([axis], t)

    def inv_sq(self, mom):
        """1/l^2, l = sk k + P, Taylor expanded in P to degree EMAX"""
        sk, cs = mom
        assert sk in (1, -1)
        # X = 2 sk k.P + P.P  (scalar poly, keys)
        X = {}
        for j, c in enumerate(cs):
            if not c:
                continue
            for mu in range(4):
                ke = [0] * 4
                ke[mu] = 1
                ee = [0] * (4 * self.NE)
                ee[4 * j + mu] = 1
                key = (0, tuple(ke), tuple(ee))
                X[key] = X.get(key, 0) + 2 * sk * c
        for (j1, c1), (j2, c2) in itertools.product(enumerate(cs), repeat=2):
            if c1 and c2:
                for mu in range(4):
                    ee = [0] * (4 * self.NE)
                    ee[4 * j1 + mu] += 1
                    ee[4 * j2 + mu] += 1
                    key = (0, self.zero_k, tuple(ee))
                    X[key] = X.get(key, 0) + c1 * c2
        res = {(1, self.zero_k, self.zero_e): 1.0}
        term = {(1, self.zero_k, self.zero_e): 1.0}
        for t in range(1, self.EMAX + 1):
            new = {}
            for (m1, k1, e1), a in term.items():
                for (m2, k2, e2), b in X.items():
                    e = tuple(x + y for x, y in zip(e1, e2))
                    if sum(e) > self.EMAX:
                        continue
                    key = (m1 + 1, tuple(x + y for x, y in zip(k1, k2)), e)
                    new[key] = new.get(key, 0) - a * b
            term = new
            for k, v in term.items():
                res[k] = res.get(k, 0) + v
        return PT([], {k: np.array(v, dtype=complex) for k, v in res.items() if v != 0})

    def mul(self, A, B, contract=()):
        """product, contracting pairs (axisA, axisB)"""
        ia = [A.axes.index(a) for a, b in contract]
        ib = [B.axes.index(b) for a, b in contract]
        axes = [a for i, a in enumerate(A.axes) if i not in ia] + [b for i, b in enumerate(B.axes) if i not in ib]
        t = {}
        kmax = getattr(self, "KMAX", None)          # loop-momentum degree beyond which no term can reach the UV part
        for (m1, k1, e1), x in A.t.items():
            de1 = sum(e1)
            dk1 = sum(k1)
            for (m2, k2, e2), y in B.t.items():
                if de1 + sum(e2) > self.EMAX:
                    continue
                if kmax is not None and dk1 + sum(k2) > kmax:
                    continue
                e = tuple(p + q for p, q in zip(e1, e2))
                key = (m1 + m2, tuple(p + q for p, q in zip(k1, k2)), e)
                z = np.tensordot(x, y, axes=(ia, ib)) if (ia or ib) else np.multiply.outer(x, y)
                if key in t:
                    t[key] = t[key] + z
                else:
                    t[key] = z
        return PT(axes, t)

    def scale(self, A, c):
        return PT(A.axes, {k: v * c for k, v in A.t.items()})

    def transpose_to(self, A, axes):
        perm = [A.axes.index(a) for a in axes]
        return PT(axes, {k: np.transpose(v, perm) for k, v in A.t.items()})

    # -- UV extraction
    def uv(self, A, r):
        """log-divergent part: returns {eexp: array} (coefficient of 1/(16 pi^2 eps) before the hat sum), given r hat
        momentum factors (their pairing sum is done by the caller).  Factor: bar pairings / prod_{i<j}(4+2i)."""
        out = {}
        for (m, ke, ee), v in A.t.items():
            s = sum(ke)
            if (s + r) % 2 or s + r + 4 != 2 * m:
                continue
            if any(a % 2 for a in ke):
                continue
            num = 1
            for a in ke:
                num *= dfact(a - 1)
            j = (s + r) // 2
            den = 1
            for i in range(j):
                den *= 4 + 2 * i
            out[ee] = out.get(ee, 0) + v * (num / den)
        return out


def dfact(n):
    r = 1
    while n > 1:
        r *= n
        n -= 2
    return r


# ----------------------------------------------------------------------------------------------- field content
PARITY = {"V": 0, "L": 1, "c": 1, "cb": 1, "D": 0}
HAS_AXIS = {"V": True, "L": True, "c": False, "cb": False, "D": False}


class Slot:
    __slots__ = ("f", "hat", "label", "col")

    def __init__(self, f, col, hat=False, label=None):
        self.f, self.col, self.hat, self.label = f, col, hat, label

    def axis(self):
        return HAS_AXIS[self.f] and not self.hat


class Term:
    """coefficient tensor over (axis slots in order) + (momentum axes); momentum axis j multiplies the momentum of
    slot mom_slots[j].  hat_mom: list of (slot, label): factor = hat momentum component of that slot.
    bilinears: list of (end_a, end_b, word): end = slot index or 'c' (constant 4-dim spinor, hat factor s_0);
    the hat matrix element is (C_hat word)_{a b}.  colour: list of tuples of colour names (F_{xyz}) or ('d', x, y)."""

    def __init__(self, slots, tensor, mom_slots=(), hat_mom=(), bilinears=(), colour=(), name="", order=0):
        self.order = order
        self.slots = slots
        self.tensor = np.array(tensor, dtype=complex)
        self.mom_slots = list(mom_slots)
        self.hat_mom = list(hat_mom)
        self.bilinears = list(bilinears)
        self.colour = list(colour)
        self.name = name
        nax = sum(1 for s in slots if s.axis()) + len(self.mom_slots)
        assert self.tensor.ndim == nax, (name, self.tensor.shape, nax)
        fs = [i for i, s in enumerate(slots) if s.f == "L"]
        used = [e for a, b, w in self.bilinears for e in (a, b) if e != "c"]
        assert sorted(used) == fs, (name, used, fs)


class Vertex:
    def __init__(self, name, terms, order):
        self.name, self.terms, self.order = name, terms, order


def can_line(a, b):
    if a.f == "V" and b.f == "V":
        return a.hat == b.hat
    if a.f == "L" and b.f == "L":
        return True
    return {a.f, b.f} == {"c", "cb"}


# ----------------------------------------------------------------------------------------------- ring evaluation
class Ring:
    def __init__(self, model, eng):
        self.M = model
        self.E = eng

    def propagator(self, sa, sb, mom_first, ax_a, ax_b):
        """value of <phi_a(p) phi_b(-p)>, a = earlier slot, p = mom_first.  Returns list of (PT, hat word, labelmerge)
        branches; hat word letters: ('K', sign)."""
        E = self.E
        den = E.inv_sq(mom_first)
        if sa.f == "V":
            if sa.hat:
                return [(den, [], True)]
            G = PT([ax_a, ax_b], {(0, E.zero_k, E.zero_e): np.eye(4, dtype=complex)})
            return [(E.mul(G, den), [], False)]
        if sa.f == "L":
            out = []
            # bar: (i/(s p^2)) pslash_bar C^-1
            mv = E.momvec(mom_first, "_mu")
            T = PT(["_mu", ax_a, ax_b], {(0, E.zero_k, E.zero_e): self.M.GCI * (1j / S_CLIFF)})
            out.append((E.mul(E.mul(mv, T, [("_mu", "_mu")]), den), [], False))
            # hat: (i/(s p^2)) gamma5 C^-1 (x) (phat . Gamma)
            sk = mom_first[0]
            if sk:
                T = PT([ax_a, ax_b], {(0, E.zero_k, E.zero_e): self.M.G5CI * (1j / S_CLIFF) * sk})
                out.append((E.mul(T, den), [("K",)], False))
            return out
        if (sa.f, sb.f) == ("c", "cb"):
            return [(den, [], False)]
        if (sa.f, sb.f) == ("cb", "c"):
            return [(E.scale(den, -1), [], False)]
        raise ValueError((sa.f, sb.f))

    def run(self, X, seq, externals, tag="", order=None):
        """X: insertion Vertex; seq: list of Vertex; externals: list of (field, ext index, colour name).
        Returns dict colour_key -> {eexp: {npow: array over external axes}}"""
        E = self.E
        verts = [X] + list(seq)
        L = len(seq)
        results = defaultdict(lambda: defaultdict(dict))
        for terms in itertools.product(*[v.terms for v in verts]):
            if order is not None and sum(t.order for t in terms) + sum(v.order for v in seq) != order:
                continue
            # ring leg choices
            choices = []
            for vi, t in enumerate(terms):
                idx = range(len(t.slots))
                choices.append([(a, b) for a in idx for b in idx if a != b])
            for legs in itertools.product(*choices):
                # legs[0] = (X.out, X.in); legs[i] = (v.in, v.out)
                lines = []
                okl = True
                for li in range(L + 1):
                    if li == 0:
                        a = (0, legs[0][0])
                        b = (1, legs[1][0]) if L else (0, legs[0][1])
                    elif li < L:
                        a = (li, legs[li][1])
                        b = (li + 1, legs[li + 1][0])
                    else:
                        a = (L, legs[L][1]) if L else None
                        b = (0, legs[0][1])
                    sa = terms[a[0]].slots[a[1]]
                    sb = terms[b[0]].slots[b[1]]
                    if not can_line(sa, sb):
                        okl = False
                        break
                    lines.append((a, b))
                if not okl:
                    continue
                ext_slots = [(vi, si) for vi, t in enumerate(terms) for si in range(len(t.slots))
                             if si not in legs[vi]]
                # match externals
                if sorted(terms[vi].slots[si].f for vi, si in ext_slots) != sorted(f for f, _, _ in externals):
                    continue
                if any(terms[vi].slots[si].hat for vi, si in ext_slots):
                    continue
                for perm in itertools.permutations(range(len(externals))):
                    assign = {}
                    okp = True
                    for (vi, si), ei in zip(ext_slots, perm):
                        if terms[vi].slots[si].f != externals[ei][0]:
                            okp = False
                            break
                        assign[(vi, si)] = ei
                    if not okp:
                        continue
                    self.evaluate(terms, legs, lines, assign, externals, results)
        return results

    def evaluate(self, terms, legs, lines, assign, externals, results):
        E = self.E
        L = len(terms) - 1
        # --- momenta (field momenta of every slot)
        Pin = [0] * E.NE
        ell = [(1, [0] * E.NE)]
        def ecoef(ei):
            spec = externals[ei][1]
            if isinstance(spec, int):
                cs = [0] * E.NE
                cs[spec] = 1
                return cs
            return list(spec)
        for vi in range(1, L + 1):
            for si in range(len(terms[vi].slots)):
                if (vi, si) in assign:
                    Pin = [a + b for a, b in zip(Pin, ecoef(assign[(vi, si)]))]
            ell.append((1, list(Pin)))
        mom = {}
        for (vi, si), ei in assign.items():
            mom[(vi, si)] = (0, ecoef(ei))
        mom[(0, legs[0][0])] = (-1, [0] * E.NE)
        mom[(0, legs[0][1])] = ell[L]
        for vi in range(1, L + 1):
            mom[(vi, legs[vi][0])] = ell[vi - 1]
            mom[(vi, legs[vi][1])] = (-ell[vi][0], [-c for c in ell[vi][1]])
        # --- positions and Grassmann sign
        pos, par = {}, []
        for vi, t in enumerate(terms):
            for si, s in enumerate(t.slots):
                pos[(vi, si)] = len(par)
                par.append(PARITY[s.f])
        order, line_pairs = [], []
        for a, b in lines:
            if pos[a] > pos[b]:
                a, b = b, a
            line_pairs.append((a, b))
            order += [pos[a], pos[b]]
        ext_order = sorted(assign, key=lambda x: assign[x])
        order += [pos[x] for x in ext_order]
        ferm = [p for p in order if par[p]]
        inv = sum(1 for i in range(len(ferm)) for j in range(i + 1, len(ferm)) if ferm[i] > ferm[j])
        coef = -1 if inv % 2 else 1
        # --- labels
        lab = {}
        counter = itertools.count()

        def glab(vi, local):
            key = (vi, local)
            if key not in lab:
                lab[key] = f"g{next(counter)}"
            return lab[key]

        knodes, node_label = [], {}
        for vi, t in enumerate(terms):
            for (si, local) in t.hat_mom:
                sk = mom[(vi, si)][0]
                if sk == 0:
                    return
                coef *= sk
                nid = ("Kh", vi, si, local)
                knodes.append(nid)
                node_label[nid] = glab(vi, local)
        merges = []
        for a, b in line_pairs:
            sa, sb = terms[a[0]].slots[a[1]], terms[b[0]].slots[b[1]]
            if sa.f == "V" and sa.hat:
                merges.append((glab(a[0], sa.label), glab(b[0], sb.label)))

        def term_pt(vi):
            t = terms[vi]
            axes = [f"a{vi}_{si}" for si, s in enumerate(t.slots) if s.axis()]
            maxes = [f"m{vi}_{j}" for j in range(len(t.mom_slots))]
            P = PT(axes + maxes, {(0, E.zero_k, E.zero_e): t.tensor})
            for j, si in enumerate(t.mom_slots):
                P = E.mul(P, E.momvec(mom[(vi, si)], "n" + maxes[j]), [(maxes[j], "n" + maxes[j])])
            return P

        def ax(slot):
            return f"a{slot[0]}_{slot[1]}"

        # --- ring product: X, line 0, v1, line 1, ..., v_L, line L
        branches = [(term_pt(0), [])]
        for li, (a, b) in enumerate(line_pairs):
            sa, sb = terms[a[0]].slots[a[1]], terms[b[0]].slots[b[1]]
            pb = self.propagator(sa, sb, mom[a], "P" + ax(a), "P" + ax(b))
            newb = []
            for (Rb, words) in branches:
                for (G, word, _) in pb:
                    if sa.axis():
                        con = [(x, "P" + x) for x in (ax(a), ax(b)) if x in Rb.axes]
                        R2 = E.mul(Rb, G, con)
                        R2.axes = [x[1:] if x.startswith("P") else x for x in R2.axes]
                    else:
                        R2 = E.mul(Rb, G)
                    newb.append((R2, words + [(li, word)]))
            branches = newb
            if li < L:
                vi = li + 1
                P = term_pt(vi)
                newb = []
                for (Rb, words) in branches:
                    P2 = PT(["Q" + x for x in P.axes], P.t)
                    con = [(x, "Q" + x) for x in P.axes if x in Rb.axes]
                    R2 = E.mul(Rb, P2, con)
                    R2.axes = [x[1:] if x.startswith("Q") else x for x in R2.axes]
                    newb.append((R2, words))
                branches = newb
        ext_axes = [ax(x) for x in ext_order if terms[x[0]].slots[x[1]].axis()]
        colour = self.colour(terms, line_pairs, assign, externals)
        if colour is None:
            return
        csign, ckey = colour
        for (Rb, words) in branches:
            assert sorted(Rb.axes) == sorted(ext_axes), (Rb.axes, ext_axes)
            Rb = E.transpose_to(Rb, ext_axes)
            H = self.hat(terms, line_pairs, words, assign, knodes, node_label, merges, glab)
            if not H:
                continue
            r, hv = H
            uv = E.uv(Rb, r)
            if not uv:
                continue
            d = results[ckey]
            for npow, h in hv.items():
                for ee, arr in uv.items():
                    dd = d.setdefault(ee, {})
                    dd[npow] = dd.get(npow, 0) + arr * (0.5 * coef * csign * h)

    def hat(self, terms, line_pairs, words, assign, knodes, node_label, merges, glab):
        """hat factor: chains/traces of Clifford words; returns (r, {npow: value}) or None"""
        nid = itertools.count()
        node_lab = dict(node_label)
        adj = defaultdict(list)
        endpoints = set()
        for vi, t in enumerate(terms):
            for bi, (ea, eb, word) in enumerate(t.bilinears):
                A = ("c", vi, bi, 0) if ea == "c" else ("s", vi, ea)
                B = ("c", vi, bi, 1) if eb == "c" else ("s", vi, eb)
                letters = []
                for local in word:
                    x = ("W", next(nid))
                    node_lab[x] = glab(vi, local)
                    letters.append(x)
                o = {"a": A, "b": B, "w": letters}
                adj[A].append(o)
                adj[B].append(o)
                if ea == "c":
                    endpoints.add(A)
                if eb == "c":
                    endpoints.add(B)
        kin = []
        wd = dict(words)
        for li, (a, b) in enumerate(line_pairs):
            if terms[a[0]].slots[a[1]].f != "L":
                continue
            letters = []
            for _ in wd[li]:
                x = ("K", next(nid))
                letters.append(x)
                kin.append(x)
            A, B = ("s", a[0], a[1]), ("s", b[0], b[1])
            o = {"a": A, "b": B, "w": letters}
            adj[A].append(o)
            adj[B].append(o)
        for (vi, si) in assign:
            if terms[vi].slots[si].f == "L":
                endpoints.add(("s", vi, si))
        used = set()
        wordlist, openf = [], []
        sign = 1

        def traverse(start, closed):
            seq, cur, s = [], start, 1
            last = start
            while True:
                cand = [o for o in adj[cur] if id(o) not in used]
                if not cand:
                    break
                o = cand[0]
                used.add(id(o))
                if o["a"] == cur:
                    seq += o["w"]
                    cur = o["b"]
                else:
                    seq += list(reversed(o["w"]))
                    if len(o["w"]) % 2:
                        s = -s
                    cur = o["a"]
                if (closed and cur == start) or ((not closed) and cur in endpoints):
                    break
            return seq, s, cur

        ext_ends = {("s", vi, si) for (vi, si) in assign if terms[vi].slots[si].f == "L"}
        for e in sorted(endpoints, key=str):
            if any(id(o) in used for o in adj[e]):
                continue
            seq, s, last = traverse(e, False)
            sign *= s
            wordlist.append(seq)
            # a chain between two constant spinors carries no field: its hat factor s0^T C_hat W s0 is a c-number
            # (the SO(n)-invariant part is the normalized trace); only chains ending on an external field are
            # operator words whose open hat indices make an evanescent operator
            openf.append(e in ext_ends or last in ext_ends)
        for x in sorted(adj, key=str):
            if all(id(o) in used for o in adj[x]):
                continue
            seq, s, _ = traverse(x, True)
            sign *= s
            wordlist.append(seq)
            openf.append(False)
        uf = {}

        def find(x):
            while uf.get(x, x) != x:
                x = uf[x]
            return x
        for a, b in merges:
            ra, rb = find(a), find(b)
            if ra != rb:
                uf[ra] = rb
        bylabel = defaultdict(list)
        for x, l in node_lab.items():
            bylabel[find(l)].append(x)
        label_edges = []
        for l, xs in bylabel.items():
            assert len(xs) == 2, ("label", l, xs)
            label_edges.append((xs[0], xs[1]))
        # closed metric loops (delta^m_m) not touching any node: one factor n each
        roots = {find(x) for pair in merges for x in pair}
        empty = sum(1 for rt in roots if rt not in bylabel)
        allK = list(knodes) + kin
        H = {}
        for m, _ in matchings(allK):
            for k, v in hat_value(wordlist, openf, label_edges, m).items():
                H[k + empty] = H.get(k + empty, 0) + v * sign
        H = {k: v for k, v in H.items() if v != 0}
        if not H:
            return None
        return len(allK), H

    def colour(self, terms, line_pairs, assign, externals):
        """colour factor: product of F_{xyz} = tr(t_x [t_y, t_z]) (gl(N), tr(t_a t_b) = delta_ab) and deltas.
        Names: ring lines e<i> (dummies), external fields and operator labels (upper case, fixed).
        Returns (sign, key) with key = (sorted F triples, sorted delta pairs), dummies canonically renamed."""
        name = {}
        for li, (a, b) in enumerate(line_pairs):
            name[a] = name[b] = f"e{li}"
        for (vi, si), ei in assign.items():
            name[(vi, si)] = externals[ei][2]
        Fs, deltas = [], []
        for vi, t in enumerate(terms):
            loc = {s.col: name[(vi, si)] for si, s in enumerate(t.slots)}
            def m(x):
                if x in loc:
                    return loc[x]
                if x.startswith("_"):
                    return f"{x}{vi}"
                return x
            for c in t.colour:
                if c[0] == "d":
                    deltas.append((m(c[1]), m(c[2])))
                else:
                    Fs.append(tuple(m(x) for x in c))
        uf = {}

        def find(x):
            while uf.get(x, x) != x:
                x = uf[x]
            return x
        isdummy = lambda x: x[0] in "e_"
        for a, b in deltas:
            ra, rb = find(a), find(b)
            if ra == rb:
                continue
            if isdummy(ra):
                uf[ra] = rb
            else:
                uf[rb] = ra
        allnames = {x for f in Fs for x in f} | {x for d in deltas for x in d}
        classes = defaultdict(list)
        for x in allnames:
            classes[find(x)].append(x)
        rep, dpairs = {}, []
        for r, xs in classes.items():
            fixed = sorted(x for x in xs if not isdummy(x))
            rp = fixed[0] if fixed else r
            for x in xs:
                rep[x] = rp
            for y in fixed[1:]:
                dpairs.append((fixed[0], y))
        Fs = [tuple(rep.get(x, x) for x in f) for f in Fs]
        sign = 1
        out = []
        for f in Fs:
            if len(set(f)) < 3:
                return None
            perm = sorted(range(3), key=lambda i: f[i])
            inv = sum(1 for i in range(3) for j in range(i + 1, 3) if perm[i] > perm[j])
            sign *= -1 if inv % 2 else 1
            out.append(tuple(f[i] for i in perm))
        dummies = sorted({x for f in out for x in f if isdummy(x)})
        best = None
        for pm in itertools.permutations(range(len(dummies))):
            mp = {d: f"x{pm[i]}" for i, d in enumerate(dummies)}
            sgn, o2 = 1, []
            for f in out:
                g = tuple(mp.get(x, x) for x in f)
                perm = sorted(range(3), key=lambda i: g[i])
                inv = sum(1 for i in range(3) for j in range(i + 1, 3) if perm[i] > perm[j])
                sgn *= -1 if inv % 2 else 1
                o2.append(tuple(g[i] for i in perm))
            o2 = tuple(sorted(o2))
            if best is None or o2 < best[1]:
                best = (sgn, o2)
        return sign * best[0], (best[1], tuple(sorted(dpairs)))

