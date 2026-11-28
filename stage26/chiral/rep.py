#!/usr/bin/env python3
"""Stage 26 (chiral): Lie-algebra data for numeric colour tensors.

Engine convention (Stage 25): Hermitian orthonormal basis t_a of the gauge algebra (tr t_a t_b = delta_ab),
nabla = d + g[V, .], F_abc = tr(t_a [t_b, t_c]); a matter field in a representation rho has
    nabla phi = d phi + g V^a rho(a) phi,   nabla phibar = d phibar - g phibar V^a rho(a)   (phibar a row vector),
with rho a representation of the complexified algebra: [rho(a), rho(b)] = sum_c F_cab rho(c).
The article's Hermitian generators (nabla phi = d phi - i g V^A t_A phi) are t = i rho.
"""
import itertools
import numpy as np


def su_basis(N):
    ts = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), dtype=complex); m[i, j] = m[j, i] = 1 / np.sqrt(2); ts.append(m)
            m = np.zeros((N, N), dtype=complex); m[i, j] = -1j / np.sqrt(2); m[j, i] = 1j / np.sqrt(2); ts.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), dtype=complex)
        for i in range(k):
            m[i, i] = 1
        m[k, k] = -k
        ts.append(m / np.sqrt(k * (k + 1)))
    return np.array(ts)


def gl_basis(N):
    import analyze as AN
    return AN.glN(N)


def structure(t):
    return np.einsum("aij,bjk,cki->abc", t, t, t) - np.einsum("aij,cjk,bki->abc", t, t, t)


def rep_fund(t):
    return t.copy()


def rep_antifund(t):
    return -np.transpose(t, (0, 2, 1))


def rep_adjoint(t):
    F = structure(t)
    return np.einsum("cab->acb", F)          # rho(a)_{cb} = F_cab


def rep_antisym2(t):
    N = t.shape[1]
    pairs = [(i, j) for i in range(N) for j in range(i + 1, N)]
    E = np.zeros((len(pairs), N, N), dtype=complex)
    for k, (i, j) in enumerate(pairs):
        E[k, i, j] = 1 / np.sqrt(2)
        E[k, j, i] = -1 / np.sqrt(2)
    # rho(a) X = t_a X + X t_a^T on antisymmetric matrices X
    out = []
    for a in range(t.shape[0]):
        R = np.zeros((len(pairs), len(pairs)), dtype=complex)
        for l in range(len(pairs)):
            Y = t[a] @ E[l] + E[l] @ t[a].T
            R[:, l] = np.einsum("kij,ij->k", E.conj(), Y)
        out.append(R)
    return np.array(out)


def check_rep(t, rho):
    F = structure(t)
    lhs = np.einsum("aij,bjk->abik", rho, rho) - np.einsum("bij,ajk->abik", rho, rho)
    rhs = np.einsum("cab,cik->abik", F, rho)
    return float(np.abs(lhs - rhs).max())


def anomaly(rho):
    """d_abc = tr rho(a){rho(b), rho(c)}"""
    return np.einsum("aij,bjk,cki->abc", rho, rho, rho) + np.einsum("aij,cjk,bki->abc", rho, rho, rho)


def sym_part(rho):
    return 0.5 * (rho + np.transpose(rho, (0, 2, 1)))


def antisym_part(rho):
    return 0.5 * (rho - np.transpose(rho, (0, 2, 1)))


MODELS = {}


def model(name):
    """gauge algebra basis t, F, and matter representations {species: rho}"""
    if name in MODELS:
        return MODELS[name]
    if name == "su5_10_5b":
        t = su_basis(5)
        reps = {"P1": rep_antisym2(t), "P2": rep_antifund(t)}
    elif name == "su3_3_3b":
        t = su_basis(3)
        reps = {"P1": rep_fund(t), "P2": rep_antifund(t)}
    elif name == "su3_3":                          # anomalous (test only)
        t = su_basis(3)
        reps = {"P1": rep_fund(t)}
    elif name == "su3_3b":                         # anomalous (test only)
        t = su_basis(3)
        reps = {"P1": rep_antifund(t)}
    elif name == "gl3_adj":
        t = gl_basis(3)
        reps = {"P1": rep_adjoint(t)}
    elif name == "su3_adj":
        t = su_basis(3)
        reps = {"P1": rep_adjoint(t)}
    else:
        raise ValueError(name)
    MODELS[name] = dict(t=t, F=structure(t), reps=reps)
    return MODELS[name]


if __name__ == "__main__":
    for name in ("gl3_adj", "su3_3_3b", "su5_10_5b"):
        m = model(name)
        print(name, "dim g =", m["t"].shape[0])
        tot = 0
        for sp_, rho in m["reps"].items():
            print("   ", sp_, "dim", rho.shape[1], " homomorphism err", round(check_rep(m["t"], rho), 12),
                  " |rho_S| =", round(float(np.abs(sym_part(rho)).max()), 4))
            tot = tot + anomaly(rho)
        print("    total cubic anomaly max |d_abc| =", round(float(np.abs(tot).max()), 12))
