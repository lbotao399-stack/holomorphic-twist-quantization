#!/usr/bin/env python3
"""Stage 31 / q2general: numeric data (C, t, Wbar) of concrete N=1 gauge theories, in the article's conventions.

Conventions (article_rewrite ch03, published (2.3)):
  [t_A, t_B] = i C^C_{AB} t_C   (Hermitian generators, C real),    C[A, B, C] := C^A_{BC}
  matter generators t[A][I, J] := (t_A)^I_J,  same algebra;  adjoint: (t_A)^C_B = i C^C_{AB}
  Wbar(phibar) = (1/6) Wbar^{IJK} phibar_I phibar_J phibar_K,   gauge invariance  (t_A)^{(M}_I Wbar^{JK)I} = 0.
Gauge algebras are given by an orthonormal Hermitian basis T_A of a matrix realization (tr T_A T_B = delta_AB),
so kappa_AB = delta_AB; nothing in the Q_2 formula uses kappa except the definition fhat_A = kappa_AB fhat^B.
"""
import itertools
import numpy as np


# ------------------------------------------------------------------------------------------- gauge algebras
def su_basis(N):
    ts = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 1 / np.sqrt(2); ts.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -1j / np.sqrt(2); m[j, i] = 1j / np.sqrt(2); ts.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), complex)
        m[:k, :k] = np.eye(k)
        m[k, k] = -k
        ts.append(m / np.sqrt(k * (k + 1)))
    return np.array(ts)


def gl_basis(N):
    """orthonormal Hermitian basis of all N x N Hermitian matrices (u(N) = gl(N) real form)"""
    return np.concatenate([np.eye(N)[None] / np.sqrt(N), su_basis(N)]) if N > 1 else np.eye(1)[None].astype(complex)


def structure_constants(T):
    """C[A,B,C] = C^A_{BC} from [T_B, T_C] = i C^A_{BC} T_A with tr T_A T_B = delta"""
    comm = np.einsum("bij,cjk->bcik", T, T) - np.einsum("cij,bjk->bcik", T, T)
    C = -1j * np.einsum("bcik,aki->abc", comm, T)
    assert np.abs(C.imag).max() < 1e-12
    return C.real.copy()


def direct_sum_algebra(blocks):
    """blocks: list of C arrays; returns block-diagonal C and the index offsets"""
    n = sum(b.shape[0] for b in blocks)
    C = np.zeros((n, n, n))
    off, offs = 0, []
    for b in blocks:
        k = b.shape[0]
        C[off:off + k, off:off + k, off:off + k] = b
        offs.append(off)
        off += k
    return C, offs


# ------------------------------------------------------------------------------------------- representations
def rep_from_matrices(T):
    """the defining representation of the matrix basis: (t_A)^I_J = (T_A)_{IJ}"""
    return T.astype(complex)


def rep_conjugate(t):
    """R-bar: t_A -> -t_A^T"""
    return -np.transpose(t, (0, 2, 1))


def rep_adjoint(C):
    """(t_A)^C_B = i C^C_{AB}"""
    return 1j * np.einsum("cab->acb", C)


def rep_direct_sum(*ts):
    nA = ts[0].shape[0]
    d = sum(t.shape[1] for t in ts)
    out = np.zeros((nA, d, d), complex)
    off = 0
    for t in ts:
        k = t.shape[1]
        out[:, off:off + k, off:off + k] = t
        off += k
    return out


def rep_embed(t, nA_total, offset):
    """a representation of one factor of a direct-sum algebra, extended by zero on the other factors"""
    nA, d, _ = t.shape
    out = np.zeros((nA_total, d, d), complex)
    out[offset:offset + nA] = t
    return out


def u1_charges(q, nA_total, offset):
    out = np.zeros((nA_total, len(q), len(q)), complex)
    out[offset] = np.diag(np.asarray(q, float))
    return out


def check_rep(C, t):
    lhs = np.einsum("aij,bjk->abik", t, t) - np.einsum("bij,ajk->abik", t, t)
    rhs = 1j * np.einsum("cab,cik->abik", C, t)
    return float(np.abs(lhs - rhs).max())


def cubic_anomaly(t):
    """kappa^R_(ABC) = 1/2 tr_R(t_A {t_B, t_C})"""
    return 0.5 * (np.einsum("aij,bjk,cki->abc", t, t, t) + np.einsum("aij,cjk,bki->abc", t, t, t))


def jacobi_residual(C):
    J = (np.einsum("eab,fec->abcf", C, C) + np.einsum("ebc,fea->abcf", C, C) + np.einsum("eca,feb->abcf", C, C))
    return float(np.abs(J).max())


# ------------------------------------------------------------------------------------------- invariant cubics
def invariant_cubics(t, tol=1e-9):
    """basis of symmetric Wbar^{IJK} with sum_I [(t_A)^M_I W^{IJK} + (t_A)^J_I W^{MIK} + (t_A)^K_I W^{MJI}] = 0"""
    nA, d, _ = t.shape
    trip = list(itertools.combinations_with_replacement(range(d), 3))
    ti = np.array(trip)
    cols = []
    for (i, j, k) in trip:
        W = np.zeros((d, d, d), complex)
        for p in set(itertools.permutations((i, j, k))):
            W[p] = 1.0
        # the symmetrized action is symmetric in (M, J, K): keep the sorted-triple rows only (memory: 8 x 1140 rows max)
        V = (np.einsum("ami,ijk->amjk", t, W) + np.einsum("aji,mik->amjk", t, W) + np.einsum("aki,mji->amjk", t, W))
        cols.append(V[:, ti[:, 0], ti[:, 1], ti[:, 2]].reshape(-1))
    A = np.array(cols).T
    if A.shape[1] == 0:
        return []
    u, s, vh = np.linalg.svd(A, full_matrices=False)
    rank = int((s > tol * max(1.0, s.max())).sum())
    null = vh[rank:].conj()
    basis = []
    for v in null:
        W = np.zeros((d, d, d), complex)
        for coef, (i, j, k) in zip(v, trip):
            for p in set(itertools.permutations((i, j, k))):
                W[p] = coef
        basis.append(W)
    return basis


def wbar_residual(t, W):
    V = (np.einsum("ami,ijk->amjk", t, W) + np.einsum("aji,mik->amjk", t, W) + np.einsum("aki,mji->amjk", t, W))
    return float(np.abs(V).max())


# ------------------------------------------------------------------------------------------- test theories
def make_theory(name, seed=0, *, keep_basis=False):
    """returns dict(name, C, t, W, notes)"""
    rng = np.random.default_rng(seed)
    if (name.startswith("su2_") or name.startswith("su3_")):
        N = int(name[2])
        T = su_basis(N)
        C = structure_constants(T)
        f, fb, ad = rep_from_matrices(T), rep_conjugate(rep_from_matrices(T)), rep_adjoint(C)
        reps = {"su2_fund": [f], "su2_adj": [ad], "su2_2+2+3": [f, f, ad], "su2_3+3+3": [ad, ad, ad],
                "su3_3+3b": [f, fb], "su3_adj": [ad], "su3_8+3+3b": [ad, f, fb], "su3_3x3+3bx3": [f, f, f, fb, fb, fb]}
        t = rep_direct_sum(*reps[name])
    elif name == "u1_q(1,-1,0)":
        C = np.zeros((1, 1, 1))
        t = u1_charges([1, -1, 0], 1, 0)
    elif name == "su2+u1_2(+1)+2(-1)+1(0)":
        T = su_basis(2)
        C, offs = direct_sum_algebra([structure_constants(T), np.zeros((1, 1, 1))])
        f = rep_embed(rep_from_matrices(T), 4, 0)
        t = rep_direct_sum(f + u1_charges([1, 1], 4, 3), f + u1_charges([-1, -1], 4, 3), u1_charges([0], 4, 3))
    elif name.startswith("gl"):
        N = int(name[2:].split("_")[0])
        T = gl_basis(N)
        C = structure_constants(T)
        t = rep_adjoint(C)
    else:
        raise ValueError(name)
    basis = invariant_cubics(t)
    W = sum((rng.normal() + 1j * rng.normal()) * B for B in basis) if basis else np.zeros((t.shape[1],) * 3, complex)
    return dict(name=name, C=C, t=t, W=W, n_inv_cubics=len(basis),
                **({"basis": basis} if keep_basis else {}),
                rep_err=check_rep(C, t), jacobi=jacobi_residual(C), W_inv_err=wbar_residual(t, W),
                anomaly=float(np.abs(cubic_anomaly(t)).max()))


def gl_adjoint_trace_theory(N, ybar=1.0):
    """gl(N), one adjoint chiral multiplet, Wbar = (ybar/3) tr(phibar^3), phibar = phibar_I T^I (T^I = T_I, kappa = 1)"""
    T = gl_basis(N)
    C = structure_constants(T)
    t = rep_adjoint(C)
    W = ybar * (np.einsum("iab,jbc,kca->ijk", T, T, T) + np.einsum("iab,kbc,jca->ijk", T, T, T))
    return dict(name=f"gl{N}_adj_trphibar3", C=C, t=t, W=W, T=T, rep_err=check_rep(C, t), W_inv_err=wbar_residual(t, W))


TEST_THEORIES = ["su2_fund", "su2_adj", "su2_2+2+3", "su2_3+3+3", "su3_3+3b", "su3_adj", "su3_8+3+3b",
                 "su3_3x3+3bx3", "u1_q(1,-1,0)", "su2+u1_2(+1)+2(-1)+1(0)"]

if __name__ == "__main__":
    for nm in TEST_THEORIES:
        th = make_theory(nm)
        print(f"{nm:28s} dim g={th['C'].shape[0]:2d} dim R={th['t'].shape[1]:2d} inv cubics={th['n_inv_cubics']:2d} "
              f"rep={th['rep_err']:.1e} jacobi={th['jacobi']:.1e} Winv={th['W_inv_err']:.1e} anomaly={th['anomaly']:.1e}")
    for N in (2, 3):
        th = gl_adjoint_trace_theory(N)
        print(th["name"], th["rep_err"], th["W_inv_err"])
