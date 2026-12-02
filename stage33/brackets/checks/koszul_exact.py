#!/usr/bin/env python3
"""Stage 33 / brackets, check K: the one-loop Koszul bracket of s_1 is s_0-exact on pairs of s_0-cocycles.

Statement tested (brackets.tex, Corollary cor:br-derivation and Proposition prop:br-onemark-consequence):
for every pair of s_0-closed local operators A, B,

    Phi_2^(1)(A, B) := s_1(AB) - s_1(A) B - (-1)^{|A|} A s_1(B)   lies in   im s_0 .

Equivalently d_1 = [s_1] is a derivation of the product of BPS_1.  This is the order-hbar shadow of the one-mark
quadratic identity (the physical counterpart of LLC eq-2-29 / eq-2-55).  It is NOT implied by the closure
s_0 s_1 + s_1 s_0 = 0: closure says s_1 is a chain map, exactness of Phi_2 on cocycles is extra information.

Engine: the letters and kernels of stage31/q2general (twist-adapted scheme): s_0 = Q_0 on the letters (c, b, gamma, beta)
with holomorphic derivatives, s_1 = Q_1 = the chain B_1 = S M S on R_1, which equals the article's one-loop kernel
eq:all-16-general network by network (stage31/q2general/README.md).  The common factor (32 pi^2)^{-1} is dropped
(exactness is scale invariant).

Procedure, per theory:
  1. cocycles: in each graded piece of two-letter words (fixed letter degree, matter number, derivative counts) the
     kernel of Q_0 is computed (SVD); every kernel vector is a cocycle A (exact ones included);
  2. for every pair (A, B) of cocycles, Phi_2^(1)(A, B) is computed and the linear problem Q_0 m = Phi is solved by least
     squares on the full graded piece of words with one letter fewer; the relative residual is recorded;
  3. controls: (N1) the same with a symmetric (wrong) pairing M; (N2) random targets in the same graded pieces;
     (N3) a non-closed A.
Letter degrees (twisted grading): c +1, b -2, gamma 0, beta -1, each holomorphic derivative -1; Q_0 and Q_1 have
degree +1.  Matter number: gamma +1, beta -1 (conserved when Wbar = 0).
Writes out/koszul_exact.json.  One process, small arrays (peak memory measured with /usr/bin/time -l).
"""
import itertools, json, os, sys, time
import numpy as np
np.seterr(all="ignore")   # spurious BLAS warnings in lstsq on random targets

HERE = os.path.dirname(os.path.abspath(__file__))
Q2DIR = os.path.abspath(os.path.join(HERE, "..", "..", "..", "stage31", "q2general"))
sys.path.insert(0, Q2DIR)
import theories as TH      # noqa: E402
import chain as CH         # noqa: E402
import closure as CL       # noqa: E402

DEG = {"c": 1, "b": -2, "g": 0, "be": -1}
MAT = {"c": 0, "b": 0, "g": 1, "be": -1}
PAR = CH.PAR
ORDER = CL.ORDER


# ----------------------------------------------------------------------------------------------- poly helpers
def pmul(P1, P2):
    out = {}
    for k1, a1 in P1.items():
        for k2, a2 in P2.items():
            CL.add(out, k1 + k2, np.multiply.outer(a1, a2))
    return out


def plin(*terms):
    """linear combination: terms = (coef, poly)"""
    out = {}
    for c, P in terms:
        for k, a in P.items():
            CL.add(out, k, c * a)
    return out


def parity(P):
    for k in P:
        return sum(PAR[X] for X, _ in k) % 2
    return 0


def grade(key):
    return (sum(DEG[X] for X, _ in key) - sum(p + q for _, (p, q) in key), sum(MAT[X] for X, _ in key),
            (sum(p for _, (p, q) in key), sum(q for _, (p, q) in key)), len(key))


def keys_of_grade(types, nlet, deg, mat, PQ, use_mat=True):
    """all sorted keys with nlet letters from types, total derivatives PQ, given degree (and matter number)"""
    P, Q = PQ
    pq_opts = [(p, q) for p in range(P + 1) for q in range(Q + 1)]
    out = set()
    for ts in itertools.combinations_with_replacement(sorted(types, key=lambda X: ORDER[X]), nlet):
        for pqs in itertools.product(pq_opts, repeat=nlet):
            if sum(a for a, _ in pqs) != P or sum(b for _, b in pqs) != Q:
                continue
            key = tuple(sorted(zip(ts, pqs), key=lambda l: (ORDER[l[0]], l[1])))
            g = grade(key)
            if g[0] != deg or (use_mat and g[1] != mat):
                continue
            out.add(key)
    return sorted(out)


def sym_basis(key, dims):
    shape = tuple(dims[X] for X, _ in key)
    D = int(np.prod(shape))
    cols = []
    for j in range(D):
        a = np.zeros(D, complex)
        a[j] = 1
        c = CL.canon({key: a.reshape(shape)})
        cols.append(c[key].reshape(-1) if key in c else np.zeros(D, complex))
    Mx = np.array(cols).T
    U, s, _ = np.linalg.svd(Mx)
    r = int((s > 1e-10).sum())
    return shape, U[:, :r]


class Space:
    """the symmetric (canonical) coordinates of a list of sorted keys"""

    def __init__(self, keys, dims):
        self.keys, self.blocks, self.off = list(keys), {}, {}
        n = 0
        for k in self.keys:
            shape, U = sym_basis(k, dims)
            self.blocks[k] = (shape, U)
            self.off[k] = n
            n += U.shape[1]
        self.n = n

    def element(self, j):
        for k in self.keys:
            shape, U = self.blocks[k]
            o = self.off[k]
            if o <= j < o + U.shape[1]:
                return {k: U[:, j - o].reshape(shape)}
        raise IndexError(j)

    def poly(self, v):
        out = {}
        for k in self.keys:
            shape, U = self.blocks[k]
            o = self.off[k]
            seg = v[o:o + U.shape[1]]
            if np.abs(seg).max(initial=0) > 0:
                out[k] = (U @ seg).reshape(shape)
        return out


def vec_of(Pc, index, dims):
    """canonical poly -> vector in the ambient (full-array) coordinates of the keys in index; extra keys -> error mass"""
    total = sum(int(np.prod([dims[X] for X, _ in k])) for k in index)
    v = np.zeros(total, complex)
    pos, off = {}, 0
    for k in index:
        pos[k] = off
        off += int(np.prod([dims[X] for X, _ in k]))
    stray = 0.0
    for k, a in Pc.items():
        if k in pos:
            v[pos[k]:pos[k] + a.size] += a.reshape(-1)
        else:
            stray = max(stray, float(np.abs(a).max()))
    return v, stray


def q0_matrix(dom, S, dims, extra_keys=()):
    imgs = [CL.canon(CL.q0(dom.element(j), S)) for j in range(dom.n)]
    keys = set(extra_keys)
    for I in imgs:
        keys |= set(I)
    index = sorted(keys, key=lambda k: (len(k), [(ORDER[X], pq) for X, pq in k]))
    cols = [vec_of(I, index, dims)[0] for I in imgs]
    Mx = np.array(cols).T if cols else np.zeros((0, 0))
    return Mx, index


MAX_ENTRIES = 1.5e7          # memory guard: largest dense Q_0 matrix (complex entries), about 240 MB


def exactness(Phi, types, S, dims, use_mat, memo):
    """relative residual of min || Q_0 m - Phi || over the graded piece of words with one letter fewer"""
    Pc = CL.canon(Phi)
    Pc = {k: a for k, a in Pc.items() if np.abs(a).max() > 1e-13}
    if not Pc:
        return {"phi_norm": 0.0, "rel_residual": 0.0, "note": "Phi = 0"}
    grades = {grade(k) for k in Pc}
    assert len(grades) == 1, grades
    deg, mat, PQ, nlet = grades.pop()
    gkey = (deg, mat, PQ, nlet)
    if gkey not in memo:
        dkeys = keys_of_grade(types, nlet - 1, deg - 1, mat, PQ, use_mat)
        tkeys = keys_of_grade(types, nlet, deg, mat, PQ, use_mat)
        dom = Space(dkeys, dims)
        tdim = sum(int(np.prod([dims[X] for X, _ in k])) for k in tkeys)
        if dom.n * tdim > MAX_ENTRIES:
            memo[gkey] = None
        else:
            Mx, index = q0_matrix(dom, S, dims, extra_keys=tkeys)
            rank = int(np.linalg.matrix_rank(Mx, tol=1e-9)) if Mx.size else 0
            memo[gkey] = (Mx, index, dom.n, rank)
    if memo[gkey] is None:
        return {"phi_norm": float(sum(np.linalg.norm(a) for a in Pc.values())), "rel_residual": None,
                "note": "skipped by the memory guard"}
    Mx, index, ndom, rank = memo[gkey]
    b, stray = vec_of(Pc, index, dims)
    assert stray == 0.0
    x, *_ = np.linalg.lstsq(Mx, b, rcond=None)
    res = np.linalg.norm(Mx @ x - b) / np.linalg.norm(b)
    # control N2: random target supported on the same keys as Phi (same graded piece)
    rng = np.random.default_rng(1)
    rnd = {k: rng.normal(size=a.shape) + 1j * rng.normal(size=a.shape) for k, a in Pc.items()}
    br, _ = vec_of(CL.canon(rnd), index, dims)
    xr, *_ = np.linalg.lstsq(Mx, br, rcond=None)
    res_r = np.linalg.norm(Mx @ xr - br) / np.linalg.norm(br)
    return {"phi_norm": float(np.linalg.norm(b)), "rel_residual": float(res), "domain_dim": ndom,
            "image_rank": rank, "target_keys": len(Pc), "random_target_rel_residual": float(res_r)}


# ----------------------------------------------------------------------------------------------- cocycles
def cocycles(types, dims, S, nlet, PQ, use_mat, tol=1e-9):
    """all graded pieces of nlet-letter words with derivative counts PQ: basis of ker Q_0 (as polys)"""
    out = []
    P, Q = PQ
    degs = set()
    for ts in itertools.combinations_with_replacement(types, nlet):
        for pqs in itertools.product([(p, q) for p in range(P + 1) for q in range(Q + 1)], repeat=nlet):
            if sum(a for a, _ in pqs) == P and sum(b for _, b in pqs) == Q:
                key = tuple(zip(ts, pqs))
                degs.add((grade(key)[0], grade(key)[1]))
    for deg, mat in sorted(degs):
        keys = keys_of_grade(types, nlet, deg, mat, PQ, use_mat)
        if not keys:
            continue
        dom = Space(keys, dims)
        if dom.n == 0:
            continue
        Mx, _ = q0_matrix(dom, S, dims)
        if Mx.size == 0:
            null = np.eye(dom.n)
        else:
            _, s, vh = np.linalg.svd(Mx)
            r = int((s > tol * max(1.0, s.max())).sum())
            null = vh[r:].conj().T
        for j in range(null.shape[1]):
            A = dom.poly(null[:, j])
            if A:
                out.append({"grade": (deg, mat, PQ, nlet), "poly": A})
    return out


def phi2(A, B, S, M, cache):
    """Phi_2^(1)(A,B) = Q_1(AB) - Q_1(A) B - (-1)^{|A|} A Q_1(B)"""
    AB = pmul(A, B)
    sA = (-1) ** parity(A)
    return plin((1.0, CL.qn(AB, 1, S, M, cache)), (-1.0, pmul(CL.qn(A, 1, S, M, cache), B)),
                (-sA, pmul(A, CL.qn(B, 1, S, M, cache))))


def q0_residual(A, S):
    C = CL.canon(CL.q0(A, S))
    return max([float(np.abs(a).max()) for a in C.values()] + [0.0])


# ----------------------------------------------------------------------------------------------- theories
def theory(name):
    T = TH.su_basis(2)
    C = TH.structure_constants(T)
    if name == "su2_pure":
        return dict(C=C, t=np.zeros((3, 1, 1), complex), W=np.zeros((1, 1, 1), complex)), ["c", "b"], True
    if name == "su2_adj_W0":
        return dict(C=C, t=TH.rep_adjoint(C), W=np.zeros((3, 3, 3), complex)), ["c", "b", "g", "be"], True
    if name == "su2_adj_trphib3":
        # Wbar = ybar * C_{IJK}-type is zero for su(2) (no d-symbol); use the gl(2) adjoint with tr phibar^3 instead
        th = TH.gl_adjoint_trace_theory(2, ybar=0.7)
        return dict(C=th["C"], t=th["t"], W=th["W"]), ["c", "b", "g", "be"], False
    if name == "su2_2+2":
        f = TH.rep_from_matrices(T)
        return dict(C=C, t=TH.rep_direct_sum(f, f), W=np.zeros((4, 4, 4), complex)), ["c", "b", "g", "be"], True
    raise ValueError(name)


def run(name, pq_list, max_pairs, wrongM=False, g=0.8):
    th, types, use_mat = theory(name)
    dims = CH.dims(th)
    S = CH.build_S(th, g)
    M = dict(CH.M_EXACT)
    if wrongM:
        M = {k: -abs(v) for k, v in M.items()}          # symmetric pairing: a deliberately wrong one-loop kernel
    cache = {}
    cocs = []
    for PQ in pq_list:
        cocs += cocycles(types, dims, S, 2, PQ, use_mat)
    cocs = [c for c in cocs if q0_residual(c["poly"], S) < 1e-9]
    # keep cocycles whose Q_1 is nonzero or which pair nontrivially; all pairs (A, B) with A, B in the list
    pairs = [(i, j) for i in range(len(cocs)) for j in range(i, len(cocs))]
    rng = np.random.default_rng(5)
    if len(pairs) > max_pairs:
        pairs = [pairs[k] for k in sorted(rng.choice(len(pairs), max_pairs, replace=False))]
    worst, worst_rand, nz, skipped, rows, memo = 0.0, 1e9, 0, 0, [], {}
    for i, j in pairs:
        A, B = cocs[i]["poly"], cocs[j]["poly"]
        Phi = phi2(A, B, S, M, cache)
        r = exactness(Phi, types, S, dims, use_mat, memo)
        if r["rel_residual"] is None:
            skipped += 1
        elif r["phi_norm"] > 1e-10:
            nz += 1
            worst = max(worst, r["rel_residual"])
            worst_rand = min(worst_rand, r["random_target_rel_residual"])
        rows.append({"A_grade": str(cocs[i]["grade"]), "B_grade": str(cocs[j]["grade"]), **r})
    return {"theory": name, "wrong_M": wrongM, "cocycles": len(cocs), "pairs": len(pairs), "pairs_with_Phi_nonzero": nz, "pairs_skipped_by_memory_guard": skipped,
            "max_rel_residual_over_nonzero_Phi": worst, "min_random_target_residual": (None if nz == 0 else worst_rand),
            "rows": rows}


def nonclosed_control(g=0.8):
    """(N3) A = kappa^{AB} b_A b_B in the adjoint-matter theory (not Q_0-closed), B = gamma_I beta^I"""
    th, types, use_mat = theory("su2_adj_W0")
    dims = CH.dims(th)
    S = CH.build_S(th, g)
    cache = {}
    A = {(("b", (0, 0)), ("b", (0, 0))): np.eye(3, dtype=complex)}
    B = {(("g", (0, 0)), ("be", (0, 0))): np.eye(3, dtype=complex)}
    Phi = phi2(A, B, S, CH.M_EXACT, cache)
    return {"A": "kappa b b (not closed)", "Q0A": q0_residual(A, S), "B": "gamma_I beta^I", "Q0B": q0_residual(B, S),
            **exactness(Phi, types, S, dims, use_mat, {})}


def main():
    t0 = time.time()
    path = os.path.join(HERE, "out", "koszul_exact.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    out = {"statement": "Phi_2^(1)(A,B) in im s_0 for s_0-closed A, B (two-letter cocycles, all graded pieces)",
           "convention": CH.CONVENTION}
    jobs = [("su2_pure", "su2_pure", [(0, 0), (1, 0), (1, 1)], 400, False),
            ("su2_adj_W0", "su2_adj_W0", [(0, 0), (1, 0)], 300, False),
            ("su2_2+2", "su2_2+2", [(0, 0)], 300, False),
            ("gl2_adj_trphibar3", "su2_adj_trphib3", [(0, 0)], 200, False),
            ("control_N1_wrong_M_su2_adj_W0", "su2_adj_W0", [(0, 0), (1, 0)], 300, True)]
    for label, nm, pq, cap, wrong in jobs:
        out[label] = run(nm, pq, cap, wrongM=wrong)
        r = out[label]
        print(label, "max residual", r["max_rel_residual_over_nonzero_Phi"], "nonzero pairs", r["pairs_with_Phi_nonzero"],
              "skipped", r["pairs_skipped_by_memory_guard"], "min random", r["min_random_target_residual"],
              f"{time.time() - t0:.0f}s", flush=True)
        json.dump(out, open(path, "w"), indent=1, default=str)
    out["control_N3_nonclosed"] = nonclosed_control()
    print("N3", out["control_N3_nonclosed"]["rel_residual"], flush=True)
    out["seconds"] = time.time() - t0
    json.dump(out, open(path, "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
