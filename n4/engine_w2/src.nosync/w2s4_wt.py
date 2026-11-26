"""Lane W2 session 4: weight bases of the R-symmetry torus T_R (rotations in the planes (4,5), (6,7), (8,9) of W_R^perp) and the
T_R-equivariant restriction of the generic psi basis.

Field transformations (qa_s1.even_terms with Wperp): delta A = H_A A (Wperp on the perp block), delta lambda = H_l lambda
(H_l = spin lift on Sigma, qa_s1.spin), antifields contragredient (delta A* = -H_A^T A*, delta lambda* = -H_l^T lambda*), scalars 0;
the parameter eta in Sigma^* transforms as lambda* (delta eta = H_ls eta).  A basis functional psi = int v1.phi_s1 v2.phi_s2 obeys
psi[phi + t H phi] = (1 + i (mu1 + mu2) t) psi[phi] when H_s1^T v1 = i mu1 v1, H_s2^T v2 = i mu2 v2; covariance of the equation
(R2(g eta)[g phi] = R2(eta)[phi], the same for psi after averaging over the compact torus) with H_ls eta = i lambda_eta eta requires
    mu1 + mu2 = -lambda_eta     (for each of the three generators).
Averaging over T_R (compact, commuting with Q, fixing b and rescaling eta) makes the restriction complete (Lemma lem:w2-complete).
Gates (t_w2s4_wt.py): eigen-relations exact; the restricted Q-columns and the tree columns of eta acquire the predicted phases when
the leg polarisations are rotated by exp(t H) (finite t), every canonical component."""
import itertools
from fractions import Fraction
import numpy as np
import hk2 as H
S1 = H.S1
PLANES = [(4, 5), (6, 7), (8, 9)]
LEG_SLOT = {'AV': 'A', 'AW': 'A', 'AsV': 'As', 'AsW': 'As', 'lamP': 'l', 'lamM': 'l', 'lamsP': 'ls', 'lamsM': 'ls',
            'c': 'c', 'cs': 'cs', 'cb': 'cb', 'cbs': 'cbs'}
DIMS = {'c': 1, 'A': 10, 'As': 10, 'l': 16, 'ls': 16, 'cs': 1, 'cb': 1, 'cbs': 1}


def gens():
    """three commuting generators {slot: H_s} (field transformation matrices)"""
    out = []
    for (M, N) in PLANES:
        HA = np.zeros((10, 10), dtype=complex); HA[M, N] = 1; HA[N, M] = -1
        Sg, Sgs = S1.spin(M, N)
        Hl = np.asarray(Sg, dtype=complex)
        d = {'A': HA, 'As': -HA.T, 'l': Hl, 'ls': -Hl.T}
        for s in ('c', 'cs', 'cb', 'cbs'):
            d[s] = np.zeros((1, 1), dtype=complex)
        d['Sgs'] = np.asarray(Sgs, dtype=complex)
        out.append(d)
    return out


GENS = gens()


def _gauss(z, den=48):
    z = complex(z)
    re = Fraction(z.real).limit_denominator(den); im = Fraction(z.imag).limit_denominator(den)
    assert abs(float(re) - z.real) < 1e-9 and abs(float(im) - z.imag) < 1e-9, z
    return complex(float(re), float(im))


def slot_basis(s):
    """joint eigenbasis of the transposed generators on slot s: columns V (Gaussian-rational entries) and weights mu (n x 3):
    H_s^T V[:, a] = i mu[a, k] V[:, a]"""
    n = DIMS[s]
    Hs = [g[s].T for g in GENS]
    comb = sum(c * h for c, h in zip((1.0, np.sqrt(2.0), np.sqrt(3.0)), Hs))
    w, V = np.linalg.eig(comb)
    vecs, mus = [], []
    # group by eigenvalue, orthonormalise inside degenerate groups is not needed: pick a Gaussian-rational basis per group
    order = np.argsort(np.round(w.imag, 8) + 1e-3 * np.round(w.real, 8))
    groups = {}
    for i in order:
        key = (round(w[i].real, 6), round(w[i].imag, 6))
        groups.setdefault(key, []).append(V[:, i])
    for key, vs in groups.items():
        A = np.column_stack(vs)
        # projector onto the eigenspace, then a Gaussian-rational basis from its column space (reduced echelon of the projector)
        P = A @ np.linalg.pinv(A)
        P = np.array([[_gauss(x, 1 << 12) if abs(x) > 1e-10 else 0 for x in row] for row in P])
        import sympy as sp
        Ps = sp.Matrix(n, n, lambda i, j: sp.nsimplify(P[i, j].real) + sp.I * sp.nsimplify(P[i, j].imag))
        R, piv = Ps.T.rref()
        for r in range(len(piv)):
            v = np.array([complex(sp.N(x)) for x in R.row(r)])
            vecs.append(v)
            mus.append([complex(v.conj() @ (h @ v) / (v.conj() @ v)) / 1j for h in Hs])
    V = np.column_stack(vecs)
    mu = np.array(mus)
    for k, h in enumerate(Hs):
        assert np.allclose(h @ V, V * (1j * mu[:, k])[None, :], atol=1e-9), ('eigen-relation', s, k)
    assert np.allclose(mu.imag, 0, atol=1e-9)
    return V, np.round(mu.real, 9)


_SB = {}


def basis(s):
    if s not in _SB:
        _SB[s] = slot_basis(s)
    return _SB[s]


def eta_weight(eta):
    """lambda_eta with H_ls eta = i lambda_eta eta for the three generators (asserts eta is a joint eigenvector)"""
    lam = []
    for g in GENS:
        v = g['ls'] @ eta
        c = complex(np.vdot(eta, v) / np.vdot(eta, eta))
        assert np.allclose(v, c * eta, atol=1e-9), 'eta is not a weight vector'
        lam.append((c / 1j).real)
    return np.array(lam)


def restriction(fam, labs, target):
    """T (len(labs) x n_restricted): generic label columns -> restricted basis (v1 (x) v2 (x) monomial (x) derivative) with
    mu1 + mu2 = target; also the descriptors of the restricted basis"""
    index = {lab: n for n, lab in enumerate(labs)}
    cols, desc = [], []
    for (deg, s1, s2, der) in fam:
        assert s1 != s2, 'identical slots not supported here'
        V1, m1 = basis(s1); V2, m2 = basis(s2)
        good = [(a, b) for a in range(V1.shape[1]) for b in range(V2.shape[1]) if np.allclose(m1[a] + m2[b], target, atol=1e-9)]
        monos = sorted({lab[0] for lab in labs if lab[1] == s1 and lab[2] == s2 and len(lab[0]) == deg})
        nus = [None] if der is None else list(range(4))
        for mono in monos:
            for nu in nus:
                for (a, b) in good:
                    col = np.zeros(len(labs), dtype=complex)
                    for i in range(DIMS[s1]):
                        if V1[i, a] == 0:
                            continue
                        for j in range(DIMS[s2]):
                            if V2[j, b] == 0:
                                continue
                            col[index[(mono, s1, s2, i, j, nu)]] += V1[i, a] * V2[j, b]
                    cols.append(col); desc.append((mono, s1, s2, a, b, nu))
    T = np.column_stack(cols) if cols else np.zeros((len(labs), 0), dtype=complex)
    return T, desc


def rot(t1, u, t, k):
    """leg polarisation of type t1 rotated by exp(t H_k)"""
    from scipy.linalg import expm
    s = LEG_SLOT[t1]
    return expm(t * GENS[k][s]) @ np.asarray(u, dtype=complex)
