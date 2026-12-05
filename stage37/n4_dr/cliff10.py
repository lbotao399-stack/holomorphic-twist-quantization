"""Ten-dimensional chiral Clifford algebra for N=4 SYM as the reduction of 10d SYM (dimensional reduction, DRED).

Conventions (Euclidean, complexified, weight exp(-S_E)):
  sig[M], sigb[M]  (M = 0..9) symmetric 16x16 matrices, sig[M] sigb[N] + sig[N] sigb[M] = 2 delta_MN.
  sigb[M] maps S^+ -> S^-, sig[M] maps S^- -> S^+ ; lambda is an S^+ column (16 Grassmann components).
  Bilinear (chi, psi)_M := chi^T sigb[M] psi  (symmetric in chi <-> psi for commuting entries).
  Directions 0..3 = spacetime (4S), 4..9 = internal W (the six scalars).  sig[9] = i*1, sigb[9] = -i*1.
All entries are Gaussian integers, stored as complex128 (exact for the sizes used here).
"""
import itertools
import numpy as np

np.seterr(all="ignore")

I2 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)
EP = np.array([[0, 1], [-1, 0]], dtype=complex)  # i*sigma_y, real antisymmetric


def kron(*ms):
    out = np.eye(1, dtype=complex)
    for m in ms:
        out = np.kron(out, m)
    return out


def _seven_antisym():
    """Seven mutually anticommuting real antisymmetric 8x8 matrices squaring to -1."""
    base = {"1": I2, "x": SX, "z": SZ, "e": EP}
    cands = []
    for w in itertools.product("1xze", repeat=3):
        if sum(c == "e" for c in w) % 2 == 1:
            cands.append(("".join(w), kron(*[base[c] for c in w])))

    def anti(a, b):
        return np.allclose(a @ b + b @ a, 0)

    # depth-first search for a 7-clique of anticommuting candidates
    best = []

    def dfs(start, chosen):
        nonlocal best
        if len(chosen) == 7:
            best = list(chosen)
            return True
        for i in range(start, len(cands)):
            if all(anti(cands[i][1], c[1]) for c in chosen):
                chosen.append(cands[i])
                if dfs(i + 1, chosen):
                    return True
                chosen.pop()
        return False

    dfs(0, [])
    assert len(best) == 7
    return [m for _, m in best]


def build():
    es = _seven_antisym()
    Sig8 = es + [np.eye(8, dtype=complex)]
    g = []
    for S in Sig8:
        m = np.zeros((16, 16), dtype=complex)
        m[:8, 8:] = S
        m[8:, :8] = S.T
        g.append(m)
    g.append(np.diag([1] * 8 + [-1] * 8).astype(complex))
    sig = [m.copy() for m in g] + [1j * np.eye(16)]
    sigb = [m.copy() for m in g] + [-1j * np.eye(16)]
    return np.array(sig), np.array(sigb)


SIG, SIGB = build()
DIM = 10
ST = [0, 1, 2, 3]          # spacetime directions
INT = [4, 5, 6, 7, 8, 9]   # internal (scalar) directions


def SigPlus(M, N):
    """Lorentz generator on S^+ : 1/2 (sig^M sigb^N - sig^N sigb^M)."""
    return 0.5 * (SIG[M] @ SIGB[N] - SIG[N] @ SIGB[M])


def chi4():
    """4d chirality on S^+ : sig^0 sigb^1 sig^2 sigb^3 (squares to +1)."""
    return SIG[0] @ SIGB[1] @ SIG[2] @ SIGB[3]


def checks():
    out = {}
    ok = True
    for M in range(10):
        ok &= np.allclose(SIG[M], SIG[M].T) and np.allclose(SIGB[M], SIGB[M].T)
    out["symmetric"] = bool(ok)
    ok = True
    for M in range(10):
        for N in range(10):
            ok &= np.allclose(SIG[M] @ SIGB[N] + SIG[N] @ SIGB[M], 2 * (M == N) * np.eye(16))
            ok &= np.allclose(SIGB[M] @ SIG[N] + SIGB[N] @ SIG[M], 2 * (M == N) * np.eye(16))
    out["clifford"] = bool(ok)
    # 10d Fierz identity: sum_M sigb^M_(ab sigb^M_c)d = 0
    T = np.einsum("Mab,Mcd->abcd", SIGB, SIGB)
    sym = T + np.transpose(T, (1, 2, 0, 3)) + np.transpose(T, (2, 0, 1, 3))
    out["fierz10_max_abs"] = float(np.abs(sym).max())
    # negative control: the same with a 4d (or 9d) subset fails
    T4 = np.einsum("Mab,Mcd->abcd", SIGB[:9], SIGB[:9])
    sym4 = T4 + np.transpose(T4, (1, 2, 0, 3)) + np.transpose(T4, (2, 0, 1, 3))
    out["fierz9_negative_control_max_abs"] = float(np.abs(sym4).max())
    c = chi4()
    out["chi4_square_is_one"] = bool(np.allclose(c @ c, np.eye(16)))
    out["chi4_trace"] = complex(np.trace(c)).real
    return out


def q_subspaces():
    """Eigenspaces of the 4d chirality on S^+: (+1) = S_+ (x) W  (Q-type), (-1) = S_- (x) W* (Qbar-type).

    Returns (P_plus, P_minus) as projectors.
    """
    c = chi4()
    Pp = 0.5 * (np.eye(16) + c)
    Pm = 0.5 * (np.eye(16) - c)
    return Pp, Pm


def cartan_R():
    """Commuting R-symmetry Cartan generators on S^+ (rotations in the planes 45, 67, 89)."""
    return [SigPlus(4, 5), SigPlus(6, 7), SigPlus(8, 9)]


def weight_spaces(P):
    """Joint eigenspaces of the R-Cartan inside the range of projector P (on S^+).

    Returns a list of (eigenvalue tuple, orthonormal basis columns)."""
    # restrict to range of P
    U, s, _ = np.linalg.svd(P)
    B = U[:, s > 0.5]
    H = cartan_R()
    # simultaneous diagonalisation of B^dag H B via a random combination
    rng = np.random.default_rng(1)
    coef = rng.normal(size=3)
    Hc = sum(c * (B.conj().T @ h @ B) for c, h in zip(coef, H))
    w, V = np.linalg.eig(Hc)
    spaces = {}
    for k in range(len(w)):
        v = B @ V[:, k]
        ev = tuple(np.round([(v.conj() @ (h @ v)) / (v.conj() @ v) for h in H], 6))
        key = tuple((complex(e).real, complex(e).imag) for e in ev)
        spaces.setdefault(key, []).append(v)
    out = []
    for key, vs in spaces.items():
        M = np.array(vs).T
        q, _ = np.linalg.qr(M)
        out.append((key, q))
    return out


def w1_pair(sign=+1):
    """Two spinors xi0, xi' of the same 4d chirality and the same R-weight (the 'W1-type pair'):
    xi0^T sigb^M xi' = 0 for all M.  sign=+1: Q-type (chi4=+1); sign=-1: Qbar-type."""
    Pp, Pm = q_subspaces()
    P = Pp if sign > 0 else Pm
    ws = weight_spaces(P)
    key, q = ws[0]
    assert q.shape[1] == 2, (key, q.shape)
    xi0, xip = q[:, 0], q[:, 1]
    gam = [xi0 @ SIGB[M] @ xip for M in range(10)]
    return xi0, xip, gam, ws


if __name__ == "__main__":
    import json
    res = checks()
    xi0, xip, gam, ws = w1_pair()
    res["w1_pair_Gamma_max_abs"] = float(np.max(np.abs(gam)))
    res["n_weight_spaces_Q"] = len(ws)
    res["weight_space_dims_Q"] = [int(q.shape[1]) for _, q in ws]
    print(json.dumps(res, indent=1))
    json.dump(res, open("out/cliff10.json", "w"), indent=1)
