#!/usr/bin/env python3
"""Stage 38 / xi2_classes: exact one-loop BMHV ring engine in the conventions of Paper I (papers/I_dr_axiomatic).

Re-implementation (exact Gaussian rationals, general commuting xi) of the design of stage25/bmhv.py:
  * d-dimensional spinors C^4 (x) S_hat; gammabar^mu = gamma^mu (x) 1, gammahat^m = gamma5 (x) Gamma^m,
    C_d = C (x) C_hat (Axiom ax:bmhv).  The four-dimensional factor is explicit (4x4 matrices of s02_axioms.tex);
    the S_hat factor is formal: every bilinear / fermion line carries a word in the Gamma's, a word read backwards
    costs (-1)^length ((C_hat W)^T = (-1)^|W| C_hat W^rev), every chain ends on u (xi, external lambda,
    external lambda^dd after the restriction |_{d=4}), and u^T C_hat W u = tr_hat W = metric part of W
    (tr 1 = 1, {Gamma^m, Gamma^n} = 2 g^mn).  Each closed hat index cycle gives n := d - 4.
  * weight e^{-S_0/hbar}: the insertion Y enters with +1, every S_0 vertex with -1/hbar, every propagator with hbar
    (s02:eq:prop):  <V V> = kappa g/p^2,  <c c'> = 1/p^2,  <lambda_A(p) lambda_B(-p)> = -i (pslash C_low)_AB / p^2,
    <D D> = -kappa.
  * every Wick contraction is generated once (labelled vertex copies; 1/m! for m equal S_0 vertices);
    Grassmann sign from the slot order  Y, v1, v2, ... ; output = coefficient of the external fields in the
    order of the `externals` list.
  * UV pole: integrand Taylor expanded in the external momenta, int d^dk/(2pi)^d k^{M1..M2j}/(k^2)^{j+2}
    -> (sum of pairings of g^{MN}) / (2^j (j+1)!) * N_loop,  N_loop = Gamma(2-d/2)/(4pi)^{d/2} -> 1/(16 pi^2 eps)
    (exact in d: the d-dependence of the tensor reduction cancels).  bar k pairs with bar k (delta), hat k with
    hat k (letters in the S_hat words).
  * Result of a graph: R(n) / (16 pi^2 eps) (n = d-4); Fin = -2 R_1 / (16 pi^2)  [(d-4)/eps -> -2], provided
    R(0) = 0 on the u-lifted legs (checked).
Colour: explicit structure constants (su(2): C_ABC = eps_ABC, kappa = delta, C_2 = 2; su(3): f_ABC, C_2 = 3).
"""
import itertools
from collections import defaultdict
from fractions import Fraction as Fr

import numpy as np


# ----------------------------------------------------------------------------------------------- exact numbers
class GQ:
    """exact Gaussian rational"""
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = re if isinstance(re, Fr) else Fr(re)
        self.im = im if isinstance(im, Fr) else Fr(im)

    @staticmethod
    def of(x):
        if isinstance(x, GQ):
            return x
        if isinstance(x, complex):
            assert x.real == int(x.real) and x.imag == int(x.imag), x
            return GQ(int(x.real), int(x.imag))
        return GQ(x, 0)

    def __add__(s, o):
        o = GQ.of(o)
        return GQ(s.re + o.re, s.im + o.im)

    __radd__ = __add__

    def __sub__(s, o):
        o = GQ.of(o)
        return GQ(s.re - o.re, s.im - o.im)

    def __rsub__(s, o):
        return GQ.of(o) - s

    def __neg__(s):
        return GQ(-s.re, -s.im)

    def __mul__(s, o):
        o = GQ.of(o)
        return GQ(s.re * o.re - s.im * o.im, s.re * o.im + s.im * o.re)

    __rmul__ = __mul__

    def __truediv__(s, o):
        o = GQ.of(o)
        den = o.re * o.re + o.im * o.im
        return GQ((s.re * o.re + s.im * o.im) / den, (s.im * o.re - s.re * o.im) / den)

    def __eq__(s, o):
        o = GQ.of(o)
        return s.re == o.re and s.im == o.im

    def __hash__(s):
        return hash((s.re, s.im))

    def __bool__(s):
        return s.re != 0 or s.im != 0

    def __repr__(s):
        if s.im == 0:
            return str(s.re)
        if s.re == 0:
            return f"{s.im}i"
        return f"({s.re}+{s.im}i)"


ZERO = GQ(0)
ONE = GQ(1)
II = GQ(0, 1)


def A(x):
    """nested list / numpy array of ints or complex -> object array of GQ"""
    a = np.array(x, dtype=object)
    out = np.empty(a.shape, dtype=object)
    for idx in np.ndindex(a.shape):
        out[idx] = GQ.of(a[idx])
    return out


def zeros(shape):
    out = np.empty(shape, dtype=object)
    for idx in np.ndindex(shape):
        out[idx] = GQ(0)
    return out


def scal(c):
    a = np.empty((), dtype=object)
    a[()] = GQ.of(c)
    return a


def is_zero(a):
    return all(not a[idx] for idx in np.ndindex(np.shape(a)))


# ----------------------------------------------------------------------------------------------- Paper I matrices
s1 = [[0, 1], [1, 0]]
s2 = [[0, -1j], [1j, 0]]
s3 = [[1, 0], [0, -1]]
i2 = [[1j, 0], [0, 1j]]
SIG = [np.array(i2), np.array(s1), np.array(s2), np.array(s3)]                   # (sigma^mu)_{a bdot}
SIGB = [np.array(i2), -np.array(s1), -np.array(s2), -np.array(s3)]               # (sigmabar^mu)^{adot b}
GAMc = []
for mu in range(4):
    g = np.zeros((4, 4), dtype=complex)
    g[0:2, 2:4] = -1j * SIG[mu]
    g[2:4, 0:2] = -1j * SIGB[mu]
    GAMc.append(g)
G5c = np.diag([1, 1, -1, -1]).astype(complex)
CUPc = np.zeros((4, 4), dtype=complex)                    # C^{alpha beta} = diag(eps^{ab}, eps_{adot bdot})
CUPc[0, 1], CUPc[1, 0] = 1, -1                            # eps^{+-} = 1
CUPc[2, 3], CUPc[3, 2] = -1, 1                            # eps_{+dot -dot} = -1
CLOWc = -CUPc                                              # C_{alpha beta} = -C^{alpha beta}
ONEc = np.eye(4, dtype=complex)

GAM = [A(g) for g in GAMc]
G5 = A(G5c)
CUP = A(CUPc)
CLOW = A(CLOWc)
ONE4 = A(ONEc)


def mm(*ms):
    r = ms[0]
    for m in ms[1:]:
        r = np.dot(r, m)
    return r


def check_matrices():
    out = {}
    d = lambda a, b: 1 if a == b else 0
    out["clifford {g^mu,g^nu}=2 delta"] = all(
        np.allclose(GAMc[m] @ GAMc[n] + GAMc[n] @ GAMc[m], 2 * d(m, n) * ONEc) for m in range(4) for n in range(4))
    out["gamma5 = -g0 g1 g2 g3"] = np.allclose(-GAMc[0] @ GAMc[1] @ GAMc[2] @ GAMc[3], G5c)
    out["C^up C_low = 1"] = np.allclose(CUPc @ CLOWc, ONEc)
    out["C gamma^mu symmetric"] = all(np.allclose(CUPc @ g, (CUPc @ g).T) for g in GAMc)
    out["C gamma5 antisymmetric"] = np.allclose(CUPc @ G5c, -(CUPc @ G5c).T)
    out["C antisymmetric"] = np.allclose(CUPc, -CUPc.T)
    out["C g5 g^mu antisym"] = all(np.allclose(CUPc @ G5c @ g, -(CUPc @ G5c @ g).T) for g in GAMc)
    out["gamma^mu C_low symmetric (propagator)"] = all(np.allclose(g @ CLOWc, (g @ CLOWc).T) for g in GAMc)
    out["gamma5 C_low antisymmetric (hat propagator)"] = np.allclose(G5c @ CLOWc, -(G5c @ CLOWc).T)
    # propagator = inverse kinetic form: S = 1/2 lam^T(-p) (i C^up pslash) lam(p);  <lam lam^T> = (i C^up pslash)^-1
    p = np.array([0.3, -1.1, 0.7, 2.0])
    ps = sum(p[m] * GAMc[m] for m in range(4))
    out["<lam lam> = -i pslash C_low / p^2"] = np.allclose(np.linalg.inv(1j * CUPc @ ps), -1j * ps @ CLOWc / (p @ p))
    # tr(g5 g g g g) = -4 eps^{0123}
    out["tr g5 g0g1g2g3 = -4"] = np.isclose(np.trace(G5c @ GAMc[0] @ GAMc[1] @ GAMc[2] @ GAMc[3]), -4)
    # lambda = (lambda_a, -lambdabar^adot): 1/2 lbar gamma^mu d lambda = -i lbar_adot sigbar^{adot b} d lambda_b  (check on numbers)
    return out


# ----------------------------------------------------------------------------------------------- colour
def structure_constants(alg):
    if alg == "su2":
        f = np.zeros((3, 3, 3), dtype=object)
        for a, b, c in itertools.product(range(3), repeat=3):
            f[a, b, c] = Fr(0)
        for (a, b, c), s in {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.items():
            f[a, b, c] = Fr(s)
        return f, 2
    raise ValueError(alg)


# ----------------------------------------------------------------------------------------------- slots / terms
PARITY = {"V": 0, "L": 1, "c": 1, "cb": 1, "D": 0, "Ld": 0, "Dd": 1, "Vd": 1, "cd": 0, "xi": 0}
SPINOR = {"L", "Ld", "xi"}


class Slot:
    __slots__ = ("f", "col", "hat", "label")

    def __init__(self, f, col=None, hat=False, label=None):
        self.f, self.col, self.hat, self.label = f, col, hat, label

    def axis(self):
        return self.f in SPINOR or (self.f in ("V", "Vd") and not self.hat)


class Term:
    """tensor over (axis slots in order) + (momentum axes, one per entry of mom_slots: bar momentum of that slot);
    hat_mom: (slot, label): hat momentum of the slot along a local hat label;
    bilinears: (end_a, end_b, word): S_hat edge between two spinor slots, word = local hat labels (read a -> b);
    colour: ('C', x, y, z) = C_{xyz} or ('d', x, y), names = slot indices (int) or local dummies (str)."""

    def __init__(self, slots, tensor, mom_slots=(), hat_mom=(), bilinears=(), colour=(), name="", coef=1):
        self.slots = slots
        self.tensor = tensor if isinstance(tensor, np.ndarray) else scal(tensor)
        if coef != 1:
            self.tensor = self.tensor * GQ.of(coef)
        self.mom_slots = list(mom_slots)
        self.hat_mom = list(hat_mom)
        self.bilinears = list(bilinears)
        self.colour = list(colour)
        self.name = name
        nax = sum(1 for s in slots if s.axis()) + len(self.mom_slots)
        assert self.tensor.ndim == nax, (name, self.tensor.shape, nax)
        sp = sorted(i for i, s in enumerate(slots) if s.f in SPINOR)
        used = sorted(e for a, b, w in self.bilinears for e in (a, b))
        assert used == sp, (name, used, sp)


class Vertex:
    def __init__(self, name, terms, sign_hbar):
        """sign_hbar: +1 for the insertion Y; -1 for an S_0 vertex (factor -1/hbar)"""
        self.name, self.terms, self.sign = name, terms, sign_hbar


# ----------------------------------------------------------------------------------------------- polynomial tensors
class PT:
    """sum_key monomial(key) * array; key = (m, kexp(4), pexp(4*NE)); monomial = k^kexp p^pexp / (k^2)^m"""
    __slots__ = ("axes", "t")

    def __init__(self, axes, t):
        self.axes = list(axes)
        self.t = t


class Eng:
    def __init__(self, n_ext, pmax):
        self.NE, self.PMAX = n_ext, pmax
        self.zk = (0,) * 4
        self.zp = (0,) * (4 * n_ext)

    def const(self, axes, arr):
        return PT(axes, {(0, self.zk, self.zp): arr})

    def momvec(self, mom, axis):
        sk, cs = mom
        t = {}
        for mu in range(4):
            if sk:
                ke = [0] * 4
                ke[mu] = 1
                v = zeros(4)
                v[mu] = GQ(sk)
                t[(0, tuple(ke), self.zp)] = v
            for j, c in enumerate(cs):
                if c:
                    pe = [0] * (4 * self.NE)
                    pe[4 * j + mu] = 1
                    key = (0, self.zk, tuple(pe))
                    v = zeros(4)
                    v[mu] = GQ(c)
                    t[key] = t[key] + v if key in t else v
        return PT([axis], t)

    def inv_sq(self, mom):
        """1/l^2, l = sk k + sum_j c_j p_j, Taylor expanded to p-degree PMAX"""
        sk, cs = mom
        assert sk in (1, -1)
        X = {}
        for j, c in enumerate(cs):
            if not c:
                continue
            for mu in range(4):
                ke = [0] * 4
                ke[mu] = 1
                pe = [0] * (4 * self.NE)
                pe[4 * j + mu] = 1
                key = (0, tuple(ke), tuple(pe))
                X[key] = X.get(key, 0) + 2 * sk * c
        for (j1, c1), (j2, c2) in itertools.product(enumerate(cs), repeat=2):
            if c1 and c2:
                for mu in range(4):
                    pe = [0] * (4 * self.NE)
                    pe[4 * j1 + mu] += 1
                    pe[4 * j2 + mu] += 1
                    key = (0, self.zk, tuple(pe))
                    X[key] = X.get(key, 0) + c1 * c2
        res = {(1, self.zk, self.zp): Fr(1)}
        term = {(1, self.zk, self.zp): Fr(1)}
        for _ in range(self.PMAX):
            new = {}
            for (m1, k1, e1), a in term.items():
                for (m2, k2, e2), b in X.items():
                    e = tuple(x + y for x, y in zip(e1, e2))
                    if sum(e) > self.PMAX:
                        continue
                    key = (m1 + 1, tuple(x + y for x, y in zip(k1, k2)), e)
                    new[key] = new.get(key, 0) - a * b
            term = new
            for k, v in term.items():
                res[k] = res.get(k, 0) + v
        return PT([], {k: scal(v) for k, v in res.items() if v != 0})

    def mul(self, Aa, Bb, contract=()):
        ia = [Aa.axes.index(a) for a, b in contract]
        ib = [Bb.axes.index(b) for a, b in contract]
        axes = [a for i, a in enumerate(Aa.axes) if i not in ia] + [b for i, b in enumerate(Bb.axes) if i not in ib]
        t = {}
        for (m1, k1, e1), x in Aa.t.items():
            for (m2, k2, e2), y in Bb.t.items():
                e = tuple(p + q for p, q in zip(e1, e2))
                if sum(e) > self.PMAX:
                    continue
                key = (m1 + m2, tuple(p + q for p, q in zip(k1, k2)), e)
                z = np.tensordot(x, y, axes=(ia, ib))
                z = np.asarray(z, dtype=object)
                t[key] = t[key] + z if key in t else z
        return PT(axes, t)

    def scale(self, Aa, c):
        c = GQ.of(c) if not isinstance(c, Fr) else GQ(c)
        return PT(Aa.axes, {k: v * c for k, v in Aa.t.items()})

    def transpose_to(self, Aa, axes):
        perm = [Aa.axes.index(a) for a in axes]
        return PT(axes, {k: np.transpose(v, perm) for k, v in Aa.t.items()})

    def uv(self, Aa, r):
        """log-divergent part, coefficient of N_loop; r hat-k letters (their pairings are summed by the caller)"""
        out = {}
        for (m, ke, pe), v in Aa.t.items():
            s = sum(ke)
            if (s + r) % 2 or s + r + 4 != 2 * m:
                continue
            if any(a % 2 for a in ke):
                continue
            num = 1
            for a in ke:
                num *= dfact(a - 1)
            j = (s + r) // 2
            den = 2 ** j
            for i in range(2, j + 2):
                den *= i
            c = GQ(Fr(num, den))
            out[pe] = out[pe] + v * c if pe in out else v * c
        return out


def dfact(n):
    r = 1
    while n > 1:
        r *= n
        n -= 2
    return r


# ----------------------------------------------------------------------------------------------- hat (S_hat) algebra
def matchings(items):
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


def hat_value(words, label_edges, kpair_edges):
    """metric part of a product of words (each word: open chain between u's or closed trace, both = normalized
    trace); label_edges + kpair_edges contract letters; returns {#cycles: coefficient}"""
    base = defaultdict(list)
    for a, b in label_edges + kpair_edges:
        base[a].append(b)
        base[b].append(a)
    total = {}
    per_word = [list(matchings(list(nodes))) for nodes in words]
    for choice in itertools.product(*per_word):
        adj = {x: list(v) for x, v in base.items()}
        sign = 1
        for (m, s) in choice:
            sign *= s
            for a, b in m:
                adj.setdefault(a, []).append(b)
                adj.setdefault(b, []).append(a)
        seen = set()
        ncyc = 0
        for start in adj:
            if start in seen:
                continue
            prev, cur = None, start
            while True:
                seen.add(cur)
                nb = adj[cur]
                assert len(nb) == 2, (cur, nb)
                nxt = nb[0] if nb[0] != prev else nb[1]
                if nb[0] == nb[1]:
                    nxt = nb[0]
                prev, cur = cur, nxt
                if cur == start:
                    break
            ncyc += 1
        total[ncyc] = total.get(ncyc, 0) + sign
    return {k: v for k, v in total.items() if v != 0}


# ----------------------------------------------------------------------------------------------- ring evaluation
def can_line(a, b):
    if a.f == "V" and b.f == "V":
        return a.hat == b.hat
    if a.f == "L" and b.f == "L":
        return True
    if a.f == "D" and b.f == "D":
        return True
    return {a.f, b.f} == {"c", "cb"}


PROPAGATING = {"V", "L", "c", "cb", "D"}


class Ring:
    def __init__(self, eng, colour_alg="su2"):
        self.E = eng
        self.F, self.C2 = structure_constants(colour_alg)
        self.ncol = self.F.shape[0]
        self.log = []

    def propagator(self, sa, sb, mom_first, ax_a, ax_b):
        """<phi_a(p) phi_b(-p)> (without hbar), p = mom_first; list of (PT, hat word, is_hatV)"""
        E = self.E
        den = E.inv_sq(mom_first)
        if sa.f == "V":
            if sa.hat:
                return [(den, [], True)]
            return [(E.mul(E.const([ax_a, ax_b], ONE4), den), [], False)]
        if sa.f == "L":
            out = []
            mv = E.momvec(mom_first, "_mu")
            T = np.empty((4, 4, 4), dtype=object)
            for mu in range(4):
                T[mu] = mm(GAM[mu], CLOW) * GQ(0, -1)
            out.append((E.mul(E.mul(mv, PT(["_mu", ax_a, ax_b], {(0, E.zk, E.zp): T}), [("_mu", "_mu")]), den), [], False))
            sk = mom_first[0]
            if sk:
                T = mm(G5, CLOW) * GQ(0, -1) * GQ(sk)
                out.append((E.mul(E.const([ax_a, ax_b], T), den), ["K"], False))
            return out
        if (sa.f, sb.f) == ("c", "cb"):
            return [(den, [], False)]
        if (sa.f, sb.f) == ("cb", "c"):
            return [(E.scale(den, -1), [], False)]
        if sa.f == "D":
            return [(E.const([], scal(-1)), [], False)]
        raise ValueError((sa.f, sb.f))

    # -- enumeration of Wick contractions forming one ring through all vertices
    def contractions(self, terms, externals):
        nv = len(terms)
        cand_int = []
        for t in terms:
            idx = [i for i, s in enumerate(t.slots) if s.f in PROPAGATING]
            cand_int.append([c for c in itertools.combinations(idx, 2)])
        for choice in itertools.product(*cand_int):
            internal = [(vi, si) for vi, c in enumerate(choice) for si in c]
            ext_slots = [(vi, si) for vi, t in enumerate(terms) for si in range(len(t.slots)) if si not in choice[vi]]
            if sorted(terms[vi].slots[si].f for vi, si in ext_slots) != sorted(f for f, _, _ in externals):
                continue
            if any(terms[vi].slots[si].hat for vi, si in ext_slots):
                continue
            for pairs in self._matchings(internal, terms):
                if not self._is_ring(pairs, nv):
                    continue
                for perm in itertools.permutations(range(len(externals))):
                    ok = True
                    assign = {}
                    for (vi, si), ei in zip(ext_slots, perm):
                        if terms[vi].slots[si].f != externals[ei][0]:
                            ok = False
                            break
                        assign[(vi, si)] = ei
                    if ok:
                        # xi is a constant, not a Wick field: one canonical assignment of xi slots to xi externals
                        xs = sorted((k, v) for k, v in assign.items() if terms[k[0]].slots[k[1]].f == "xi")
                        if [v for _, v in xs] != sorted(v for _, v in xs):
                            continue
                        yield pairs, assign

    def _matchings(self, items, terms):
        if not items:
            yield []
            return
        a = items[0]
        for j in range(1, len(items)):
            b = items[j]
            if a[0] == b[0]:
                continue
            if not can_line(terms[a[0]].slots[a[1]], terms[b[0]].slots[b[1]]):
                continue
            rest = items[1:j] + items[j + 1:]
            for m in self._matchings(rest, terms):
                yield [(a, b)] + m

    @staticmethod
    def _is_ring(pairs, nv):
        adj = defaultdict(list)
        for a, b in pairs:
            adj[a[0]].append(b[0])
            adj[b[0]].append(a[0])
        seen, stack = {0}, [0]
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        return len(seen) == nv

    def run(self, verts, externals, ext_colours, multiplicity=1, record=False):
        """verts: [Y, v1, ...] (Vertex objects); externals: list of (field, momentum spec, name);
        ext_colours: dict name -> colour value (int) for coloured externals.
        Returns {pexp: {npow: array over external axes}} (coefficient of N_loop * hbar), summed over all
        contractions and branches, times 1/multiplicity."""
        results = defaultdict(lambda: defaultdict(lambda: None))
        per_graph = []
        for terms in itertools.product(*[v.terms for v in verts]):
            vsign = 1
            for v in verts:
                vsign *= v.sign
            for pairs, assign in self.contractions(terms, externals):
                r = self.evaluate(terms, pairs, assign, externals, ext_colours, vsign, multiplicity)
                if r is None:
                    continue
                for pe, hv in r.items():
                    for npow, arr in hv.items():
                        cur = results[pe][npow]
                        results[pe][npow] = arr if cur is None else cur + arr
                if record:
                    per_graph.append(([t.name for t in terms], pairs, assign, r))
        out = {pe: {k: v for k, v in d.items() if v is not None} for pe, d in results.items()}
        if record:
            return out, per_graph
        return out

    def evaluate(self, terms, pairs, assign, externals, ext_colours, vsign, multiplicity):
        E = self.E
        nv = len(terms)
        # ---- momenta: traverse the ring from Y
        adj = defaultdict(list)
        for a, b in pairs:
            adj[a].append(b)
            adj[b].append(a)
        partner = {}
        for a, b in pairs:
            partner[a] = b
            partner[b] = a
        internal_of = defaultdict(list)
        for a, b in pairs:
            internal_of[a[0]].append(a[1])
            internal_of[b[0]].append(b[1])

        def ecoef(ei):
            spec = externals[ei][1]
            if spec is None:
                return [0] * E.NE
            if isinstance(spec, int):
                cs = [0] * E.NE
                cs[spec] = 1
                return cs
            return list(spec)
        mom = {}
        for (vi, si), ei in assign.items():
            mom[(vi, si)] = (0, ecoef(ei))
        start_out = (0, min(internal_of[0]))
        ell = (1, [0] * E.NE)           # line momentum flowing out of Y along start_out
        cur_out = start_out
        mom[start_out] = (-1, [0] * E.NE)
        visited = 0
        ring_lines = []
        while True:
            nxt_in = partner[cur_out]
            ring_lines.append((cur_out, nxt_in))
            mom[nxt_in] = (ell[0], list(ell[1]))
            vi = nxt_in[0]
            if vi == 0:
                break
            ext_in = [0] * E.NE
            for si in range(len(terms[vi].slots)):
                if (vi, si) in assign:
                    ext_in = [x + y for x, y in zip(ext_in, ecoef(assign[(vi, si)]))]
            ell = (ell[0], [x + y for x, y in zip(ell[1], ext_in)])
            out_si = [s for s in internal_of[vi] if s != nxt_in[1]][0]
            cur_out = (vi, out_si)
            mom[cur_out] = (-ell[0], [-x for x in ell[1]])
            visited += 1
            assert visited <= nv
        # ---- Grassmann sign
        pos, par = {}, []
        for vi, t in enumerate(terms):
            for si, s in enumerate(t.slots):
                pos[(vi, si)] = len(par)
                par.append(PARITY[s.f])
        order, line_pairs = [], []
        for a, b in pairs:
            if pos[a] > pos[b]:
                a, b = b, a
            line_pairs.append((a, b))
            order += [pos[a], pos[b]]
        ext_order = sorted(assign, key=lambda x: assign[x])
        order += [pos[x] for x in ext_order]
        ferm = [p for p in order if par[p]]
        inv = sum(1 for i in range(len(ferm)) for j in range(i + 1, len(ferm)) if ferm[i] > ferm[j])
        coef = Fr(-1 if inv % 2 else 1) * vsign / multiplicity
        # ---- colour
        col = self.colour(terms, line_pairs, assign, externals, ext_colours)
        if col == 0:
            return None
        coef *= col
        # ---- hat labels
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
                    return None
                coef *= sk
                nid = ("Kh", vi, si, local)
                knodes.append(nid)
                node_label[nid] = glab(vi, local)
        merges = []
        for a, b in line_pairs:
            sa, sb = terms[a[0]].slots[a[1]], terms[b[0]].slots[b[1]]
            if sa.f == "V" and sa.hat:
                merges.append((glab(a[0], sa.label), glab(b[0], sb.label)))

        def ax(slot):
            return f"a{slot[0]}_{slot[1]}"

        def term_pt(vi):
            t = terms[vi]
            axes = [ax((vi, si)) for si, s in enumerate(t.slots) if s.axis()]
            maxes = [f"m{vi}_{j}" for j in range(len(t.mom_slots))]
            P = E.const(axes + maxes, t.tensor)
            for j, si in enumerate(t.mom_slots):
                P = E.mul(P, E.momvec(mom[(vi, si)], "n" + maxes[j]), [(maxes[j], "n" + maxes[j])])
            return P

        # ---- contract along the ring: Y, line, vertex, line, ..., closing line
        lidx = {frozenset(p): li for li, p in enumerate(line_pairs)}
        branches = [(term_pt(0), [])]
        have = {0}
        for (o, i) in ring_lines:
            li = lidx[frozenset((o, i))]
            a, b = line_pairs[li]
            sa, sb = terms[a[0]].slots[a[1]], terms[b[0]].slots[b[1]]
            pb = self.propagator(sa, sb, mom[a], "P" + ax(a), "P" + ax(b))
            newb = []
            for (Rb, words) in branches:
                for (G, word, _) in pb:
                    con = [(ax(x), "P" + ax(x)) for x in (a, b) if sa.axis() and ax(x) in Rb.axes]
                    newb.append((E.mul(Rb, G, con), words + [(li, word)]))
            branches = newb
            vi = i[0]
            if vi not in have:
                have.add(vi)
                T = term_pt(vi)
                newb = []
                for (Rb, words) in branches:
                    con = [("P" + x, x) for x in T.axes if "P" + x in Rb.axes]
                    newb.append((E.mul(Rb, T, con), words))
                branches = newb
        ext_axes = [ax(x) for x in ext_order if terms[x[0]].slots[x[1]].axis()]
        out = {}
        for (Rb, words) in branches:
            assert sorted(Rb.axes) == sorted(ext_axes), (Rb.axes, ext_axes)
            Rb = E.transpose_to(Rb, ext_axes)
            H = self.hat(terms, line_pairs, words, assign, knodes, node_label, merges, glab)
            if not H:
                continue
            r, hv = H
            uv = E.uv(Rb, r)
            for pe, arr in uv.items():
                for npow, h in hv.items():
                    val = arr * GQ(coef * h)
                    d = out.setdefault(pe, {})
                    d[npow] = d[npow] + val if npow in d else val
        return out

    def hat(self, terms, line_pairs, words, assign, knodes, node_label, merges, glab):
        nid = itertools.count()
        node_lab = dict(node_label)
        adj = defaultdict(list)
        endpoints = set()
        for vi, t in enumerate(terms):
            for bi, (ea, eb, word) in enumerate(t.bilinears):
                Aa, Bb = ("s", vi, ea), ("s", vi, eb)
                letters = []
                for local in word:
                    x = ("W", next(nid))
                    node_lab[x] = glab(vi, local)
                    letters.append(x)
                o = {"a": Aa, "b": Bb, "w": letters}
                adj[Aa].append(o)
                adj[Bb].append(o)
            for si, s in enumerate(t.slots):
                if s.f == "xi":
                    endpoints.add(("s", vi, si))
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
            Aa, Bb = ("s", a[0], a[1]), ("s", b[0], b[1])
            o = {"a": Aa, "b": Bb, "w": letters}
            adj[Aa].append(o)
            adj[Bb].append(o)
        for (vi, si) in assign:
            if terms[vi].slots[si].f in ("L", "Ld"):
                endpoints.add(("s", vi, si))
        used = set()
        wordlist = []
        sign = 1

        def traverse(start, closed):
            seq, cur, s = [], start, 1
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
            return seq, s

        for e in sorted(endpoints, key=str):
            if any(id(o) in used for o in adj[e]):
                continue
            seq, s = traverse(e, False)
            sign *= s
            wordlist.append(seq)
        for x in sorted(adj, key=str):
            if all(id(o) in used for o in adj[x]):
                continue
            seq, s = traverse(x, True)
            sign *= s
            wordlist.append(seq)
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
        roots = {find(x) for pair in merges for x in pair}
        empty = sum(1 for rt in roots if rt not in bylabel)
        allK = list(knodes) + kin
        Hh = {}
        for m, _ in matchings(allK):
            for k, v in hat_value(wordlist, label_edges, m).items():
                Hh[k + empty] = Hh.get(k + empty, 0) + v * sign
        Hh = {k: v for k, v in Hh.items() if v != 0}
        if not Hh:
            return None
        return len(allK), Hh

    def colour(self, terms, line_pairs, assign, externals, ext_colours):
        """explicit colour sum: product of C_{xyz} and deltas, internal lines summed, externals fixed"""
        F = self.F
        nc = self.ncol
        # name every slot colour: internal lines -> dummy l<i>, externals -> fixed value
        name = {}
        for li, (a, b) in enumerate(line_pairs):
            name[a] = name[b] = ("line", li)
        for (vi, si), ei in assign.items():
            nm = externals[ei][2]
            if nm in ext_colours:
                name[(vi, si)] = ("fix", ext_colours[nm])
        factors = []
        for vi, t in enumerate(terms):
            def m(x):
                if isinstance(x, int):
                    return name.get((vi, x), None)
                return ("loc", vi, x)
            for c in t.colour:
                if c[0] == "d":
                    factors.append(("d", m(c[1]), m(c[2])))
                else:
                    factors.append(("C", m(c[1]), m(c[2]), m(c[3])))
        idx_names = sorted({x for f in factors for x in f[1:] if x is not None and x[0] != "fix"}, key=str)
        assert all(x is not None for f in factors for x in f[1:]), factors
        total = Fr(0)
        for vals in itertools.product(range(nc), repeat=len(idx_names)):
            env = dict(zip(idx_names, vals))
            v = Fr(1)
            for f in factors:
                ids = [x[1] if x[0] == "fix" else env[x] for x in f[1:]]
                if f[0] == "d":
                    if ids[0] != ids[1]:
                        v = 0
                        break
                else:
                    v *= F[ids[0], ids[1], ids[2]]
                    if v == 0:
                        break
            total += v
        return total
