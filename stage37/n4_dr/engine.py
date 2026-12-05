"""Numeric Wick engine: one-loop residues (UV poles) in dimensional reduction at D = 4.

Euclidean weight exp(-S_E).  Terms are monomials of the action (entering as -S_E), of the operator, or of a
breaking vertex.  The engine enumerates every complete Wick contraction of the internal slots that forms a single
one-loop cycle through all terms, routes the loop momentum l around the cycle (external momenta = 0), applies the
Grassmann signs of Wick's theorem, and returns the amputated amplitude as a tensor over the external slots, in the
global order of the slots (operator form: the uncontracted fields stay in their original order).

Residue convention: for an integrand homogeneous of degree -4 in l,
    [ int d^D l/(2pi)^D  f(l) ]_{1/eps} = (1/16 pi^2) < f >_{S^3},      D = 4 - 2 eps,
and the coefficient of (4-D)^{-1} is twice that.  The sphere average is exact on a spherical design
(the 120 vertices of the 600-cell form an 11-design on S^3).

Propagators (momentum k flowing from the second field's position to the first's):
  <A^a_M A^b_N> = delta^ab [delta_MN - (1 - xi) k_M k_N / k^2] / k^2   (spacetime M, N; internal: delta_MN / k^2)
  <lambda^a_alpha lambda^b_beta> = delta^ab ( -i sig.k / k^2 )_{alpha beta}
"""
import itertools
import math
import numpy as np
from cliff10 import SIG, SIGB

np.seterr(all="ignore")


# ----------------------------------------------------------------------------- colour
def su2():
    f = np.zeros((3, 3, 3))
    for a, b, c in itertools.permutations(range(3)):
        f[a, b, c] = np.sign(np.linalg.det(np.eye(3)[[a, b, c]]))
    return f, 2


def su3():
    f = np.zeros((8, 8, 8))
    vals = {(0, 1, 2): 1.0, (0, 3, 6): 0.5, (0, 4, 5): -0.5, (1, 3, 5): 0.5, (1, 4, 6): 0.5,
            (2, 3, 4): 0.5, (2, 5, 6): -0.5, (3, 4, 7): math.sqrt(3) / 2, (5, 6, 7): math.sqrt(3) / 2}
    for (a, b, c), v in vals.items():
        for p in itertools.permutations(range(3)):
            idx = tuple((a, b, c)[i] for i in p)
            sgn = np.sign(np.linalg.det(np.eye(3)[list(p)]))
            f[idx] = sgn * v
    return f, 3


# ----------------------------------------------------------------------------- sphere design
def design600():
    phi = (1 + 5 ** 0.5) / 2
    pts = set()
    for i in range(4):
        for s in (1, -1):
            v = [0.0] * 4
            v[i] = s
            pts.add(tuple(v))
    for signs in itertools.product((0.5, -0.5), repeat=4):
        pts.add(signs)
    base = [phi / 2, 0.5, 1 / (2 * phi), 0.0]
    even_perms = [p for p in itertools.permutations(range(4))
                  if np.linalg.det(np.eye(4)[list(p)]) > 0]
    for p in even_perms:
        for signs in itertools.product((1, -1), repeat=3):
            v = [0.0] * 4
            vals = [base[0] * signs[0], base[1] * signs[1], base[2] * signs[2], 0.0]
            for k in range(4):
                v[p[k]] = vals[k]
            pts.add(tuple(round(x, 15) for x in v))
    P = np.array(sorted(pts))
    assert P.shape == (120, 4), P.shape
    return P


DESIGN = design600()


def design24():
    """Vertices of the 24-cell: a spherical 5-design on S^3 (exact for numerators of degree <= 5 on the sphere)."""
    pts = [np.eye(4)[i] * s for i in range(4) for s in (1, -1)]
    pts += [np.array(v) for v in itertools.product((0.5, -0.5), repeat=4)]
    return np.array(pts)


DESIGN24 = design24()


# ----------------------------------------------------------------------------- terms
class Term:
    """A monomial: list of slots (kind, comp_dim) and a tensor function of the slot momenta.

    kind in {'A', 'L'};  'L' is Grassmann.  tensor_fn(moms) -> array with axes (c1, m1, c2, m2, ...)."""

    def __init__(self, name, kinds, tensor_fn, extra=0):
        self.name = name
        self.kinds = kinds
        self.tensor_fn = tensor_fn
        self.extra = extra  # number of trailing open axes (operator basis labels), carried to the output


def comp_dim(kind):
    return 10 if kind == "A" else 16


# vertices of -S_E (coupling g = 1; every one-loop graph here is O(g^2))
def V_AAA(f, g=1.0):
    """-S_3,  S_3 = g f^{abc} (d_M A^a_N) A^b_M A^c_N."""
    T0 = -g * np.einsum("abc,NP->aNbcP", f, np.eye(10)).astype(complex)  # (a,N,b,c,P)
    def fn(moms):
        p1 = np.zeros(10, dtype=complex)
        p1[:4] = np.asarray(moms[0], dtype=complex)
        return np.einsum("aNbcP,M->aNbMcP", T0, 1j * p1)
    return Term("AAA", ["A", "A", "A"], fn)


def V_AAAA(f, g=1.0):
    """-S_4,  S_4 = 1/4 g^2 f^{xab} f^{xcd} A^a_M A^b_N A^c_M A^d_N."""
    T = -0.25 * g * g * np.einsum("xab,xcd,MP,NQ->aMbNcPdQ", f, f, np.eye(10), np.eye(10)).astype(complex)
    def fn(moms):
        return T
    return Term("AAAA", ["A", "A", "A", "A"], fn)


def V_LLA(f, g=1.0, comps=range(10)):
    """-Y, Y = 1/2 g f^{abc} lambda^a sigb^M lambda^c A^b_M  (gauge + Yukawa couplings)."""
    S = np.zeros((10, 16, 16), dtype=complex)
    for M in comps:
        S[M] = SIGB[M]
    T = -0.5 * g * np.einsum("abc,Mxy->axcybM", f, S)
    def fn(moms):
        return T
    return Term("LLA", ["L", "L", "A"], fn)


def Fierz_vertex(f, xi0, g=1.0, sign=+1.0):
    """sign * F(xi0), F = 1/2 g f^{abc} (lambda^a sigb^M lambda^c)(xi0 sigb_M lambda^b), slots (L^a, L^c, L^b)."""
    xs = np.einsum("g,Mgd->Md", xi0, SIGB)  # (xi0 sigb_M)_delta
    T = sign * 0.5 * g * np.einsum("abc,Mxy,Md->axcybd", f, SIGB, xs)
    def fn(moms):
        return T
    return Term("F", ["L", "L", "L"], fn)


# ----------------------------------------------------------------------------- operators
def op_AA(T, nadj):
    """K_T = T_{MN} A^a_M A^a_N (T a 10x10 symmetric matrix)."""
    def fn(moms):
        return np.einsum("ab,MN->aMbN", np.eye(nadj), T)
    return Term("O_AA", ["A", "A"], fn)


def op_AL(T, xi, nadj, factor=2.0):
    """factor * T_{IJ} A^a_I (xi^T sigb_J lambda^a): Q_0(xi) of T_{IJ} A_I A_J (factor 2)."""
    xs = np.einsum("g,Jgd->Jd", xi, SIGB)
    def fn(moms):
        return factor * np.einsum("ab,IJ,Jd->aIbd", np.eye(nadj), T, xs)
    return Term("O_AL", ["A", "L"], fn)


def op_basis_AL(nadj):
    """Basis of the gauge-invariant two-letter operators A^a_M lambda^a_beta (all M, beta): extra axes (M, beta)."""
    out = np.einsum("ab,MP,xy->aMbxPy", np.eye(nadj), np.eye(10), np.eye(16)).astype(complex)
    def fn(moms):
        return out
    return Term("basis_AL", ["A", "L"], fn, extra=2)


def op_basis_AA(nadj):
    """Basis A^a_M A^a_N with extra axes (M, N)."""
    def fn(moms):
        return np.einsum("ab,MP,NQ->aMbNPQ", np.eye(nadj), np.eye(10), np.eye(10)).astype(complex)
    return Term("basis_AA", ["A", "A"], fn, extra=2)


def op_LA_spinor(T, nadj):
    """Open-spinor family: T_{I} A^a_I lambda^a_beta for all beta: tensor (a, I, b, beta) -> extra axis beta.

    Returned as a list of 16 Terms (one per beta)."""
    terms = []
    for beta in range(16):
        def fn(moms, beta=beta):
            out = np.zeros((nadj, 10, nadj, 16), dtype=complex)
            for I in range(10):
                if T[I] != 0:
                    out[:, I, :, beta] = T[I] * np.eye(nadj)
            return out
        terms.append(Term(f"A_I lam_{beta}", ["A", "L"], fn))
    return terms


# ----------------------------------------------------------------------------- propagators
def prop(kind, k, xi_gf=1.0):
    k2 = np.dot(k, k)
    if kind == "A":
        P = np.eye(10, dtype=complex) / k2
        kk = np.zeros(10, dtype=complex)
        kk[:4] = k
        P -= (1 - xi_gf) * np.outer(kk, kk) / k2 ** 2
        return P
    else:
        return -1j * np.einsum("M,Mab->ab", np.concatenate([np.asarray(k, dtype=complex), np.zeros(6)]), SIG) / k2


# ----------------------------------------------------------------------------- enumeration
def perm_sign(seq):
    seq = list(seq)
    s = 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                s = -s
    return s


def matchings(slots):
    if not slots:
        yield []
        return
    a = slots[0]
    for i in range(1, len(slots)):
        b = slots[i]
        rest = slots[1:i] + slots[i + 1:]
        for m in matchings(rest):
            yield [(a, b)] + m


def one_loop_graphs(terms, ext_kinds):
    """Yield (ext_slots, contractions, cycle) for every one-loop single-cycle contraction.

    Slots are (term_index, slot_index); global order = lexicographic.  ext_kinds: multiset of external kinds."""
    all_slots = [(t, s) for t, T in enumerate(terms) for s in range(len(T.kinds))]
    kind = {sl: terms[sl[0]].kinds[sl[1]] for sl in all_slots}
    nT = len(terms)
    for ext in itertools.combinations(all_slots, len(ext_kinds)):
        if sorted(kind[e] for e in ext) != sorted(ext_kinds):
            continue
        internal = [sl for sl in all_slots if sl not in ext]
        if len(internal) != 2 * nT:
            continue
        for m in matchings(internal):
            ok = all(kind[a] == kind[b] and a[0] != b[0] for a, b in m)
            if not ok:
                continue
            deg = [0] * nT
            for a, b in m:
                deg[a[0]] += 1
                deg[b[0]] += 1
            if any(d != 2 for d in deg):
                continue
            # single cycle check
            adj = {t: [] for t in range(nT)}
            for e, (a, b) in enumerate(m):
                adj[a[0]].append((b[0], e))
                adj[b[0]].append((a[0], e))
            seen = {0}
            stack = [0]
            while stack:
                t = stack.pop()
                for u, _ in adj[t]:
                    if u not in seen:
                        seen.add(u)
                        stack.append(u)
            if len(seen) != nT:
                continue
            yield list(ext), m


def route(terms, m, l, ext_moms=None):
    """Incoming momentum of each slot for loop momentum l on the first cycle edge, external momenta injected."""
    nT = len(terms)
    ext_moms = ext_moms or {}
    inj = [np.zeros(4, dtype=complex) for _ in range(nT)]
    for sl, p in ext_moms.items():
        inj[sl[0]] = inj[sl[0]] + p
    adj = {t: [] for t in range(nT)}
    for e, (a, b) in enumerate(m):
        adj[a[0]].append(e)
        adj[b[0]].append(e)
    moms = {}
    t = 0
    prev_e = None
    visited = set()
    q = np.array(l, dtype=complex)
    for _ in range(nT):
        es = [e for e in adj[t] if e != prev_e and e not in visited]
        e = es[0]
        visited.add(e)
        a, b = m[e]
        src, dst = (a, b) if a[0] == t else (b, a)
        moms[src] = -q
        moms[dst] = +q
        prev_e = e
        t = dst[0]
        q = q + inj[t]
    return moms


_GRAPH_CACHE = {}
_PATH_CACHE = {}


def _graphs(terms, ext_kinds):
    # the enumeration depends only on the slot kinds of the terms (never key on id(): ids are reused)
    key = (tuple(tuple(T.kinds) for T in terms), tuple(ext_kinds))
    if key not in _GRAPH_CACHE:
        _GRAPH_CACHE[key] = list(one_loop_graphs(terms, ext_kinds))
    return _GRAPH_CACHE[key]


def amplitude(terms, ext_kinds, l, xi_gf=1.0, filt=None, ext_mom_fn=None):
    """Sum of all one-loop single-cycle graphs at loop momentum l (externals at zero momentum).

    Returns dict: tuple(ext_slots) -> tensor over (c, m) axes of ext slots in global order."""
    out = {}
    for ext, m in _graphs(terms, ext_kinds):
        if filt is not None and not filt(ext, m):
            continue
        em = ext_mom_fn(ext) if ext_mom_fn is not None else {e: np.zeros(4) for e in ext}
        moms = route(terms, m, l, em)
        for e in ext:
            moms[e] = np.array(em[e], dtype=complex)
        # Grassmann sign
        ferm = lambda sl: terms[sl[0]].kinds[sl[1]] == "L"
        order = []
        for a, b in m:
            if ferm(a):
                first, second = (a, b) if a < b else (b, a)
                order += [first, second]
        order += [e for e in ext if ferm(e)]
        glob = sorted([sl for sl in order])
        sign = perm_sign([glob.index(x) for x in order])
        # einsum assembly
        letters = iter("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ")
        ax = {}
        for t, T in enumerate(terms):
            for s in range(len(T.kinds)):
                ax[(t, s)] = (next(letters), next(letters))
        ops, subs = [], []
        extra_letters = ""
        for t, T in enumerate(terms):
            ms = [moms[(t, s)] for s in range(len(T.kinds))]
            ops.append(T.tensor_fn(ms))
            ex = "".join(next(letters) for _ in range(T.extra))
            extra_letters += ex
            subs.append("".join(ax[(t, s)][0] + ax[(t, s)][1] for s in range(len(T.kinds))) + ex)
        nadj = ops[0].shape[0]
        for a, b in m:
            first, second = (a, b) if a < b else (b, a)
            kd = terms[first[0]].kinds[first[1]]
            # momentum flowing from second to first = incoming momentum at first's vertex
            k = moms[first]
            P = prop(kd, k, xi_gf)
            ops.append(np.einsum("ab,xy->axby", np.eye(nadj), P))
            subs.append(ax[first][0] + ax[first][1] + ax[second][0] + ax[second][1])
        outsub = "".join(ax[e][0] + ax[e][1] for e in ext) + extra_letters
        expr = ",".join(subs) + "->" + outsub
        pkey = (expr, tuple(o.shape for o in ops))
        if pkey not in _PATH_CACHE:
            _PATH_CACHE[pkey] = np.einsum_path(expr, *ops, optimize="optimal" if len(ops) <= 6 else "greedy")[0]
        val = sign * np.einsum(expr, *ops, optimize=_PATH_CACHE[pkey])
        key = tuple(ext)
        out[key] = out.get(key, 0) + val
    return out


def residue(terms, ext_kinds, xi_gf=1.0, filt=None, design=None):
    """(1/eps)-coefficient times 16 pi^2 of the sum of one-loop graphs, per external-slot assignment."""
    P = DESIGN if design is None else design
    acc = {}
    for l in P:
        amp = amplitude(terms, ext_kinds, np.array(l, dtype=float), xi_gf, filt)
        for k, v in amp.items():
            acc[k] = acc.get(k, 0) + v
    return {k: v / len(P) for k, v in acc.items()}


def residue_ext(terms, ext_kinds, ext_mom_fn, xi_gf=1.0, filt=None, R=200.0, nroot=24, design=None):
    """UV pole (16 pi^2 x coefficient of 1/eps) with non-zero external momenta.

    The Lambda^0 coefficient of Lambda^4 f(Lambda lhat) is extracted exactly (up to O(R^-nroot)) by averaging over
    Lambda = R exp(2 pi i k/nroot); then averaged over the sphere design."""
    P = DESIGN if design is None else design
    acc = {}
    for lh in P:
        for k in range(nroot):
            Lam = R * np.exp(2j * np.pi * k / nroot)
            amp = amplitude(terms, ext_kinds, Lam * np.array(lh, dtype=complex), xi_gf, filt, ext_mom_fn)
            for key, v in amp.items():
                acc[key] = acc.get(key, 0) + v * Lam ** 4
    n = len(P) * nroot
    return {k: v / n for k, v in acc.items()}
