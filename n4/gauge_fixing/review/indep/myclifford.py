"""
Independent realisation of Cl(10) (Euclidean) built from Pauli tensor products (not from the
two-component formulas used by the authors).  Sigma = +1 eigenspace of Gamma11, Sigma^* = -1 eigenspace.
Pairing (-,-): Sigma x Sigma^* -> C from a matrix C with C Gamma_M = Gamma_M^T C (so rho(v) is symmetric).
Gamma(Q1,Q2)^M = (rho(e_M) Q1, Q2).
"""
import sympy as sp
from functools import lru_cache

I = sp.I
s0 = sp.eye(2)
s1 = sp.Matrix([[0, 1], [1, 0]])
s2 = sp.Matrix([[0, -I], [I, 0]])
s3 = sp.Matrix([[1, 0], [0, -1]])


def kron(*ms):
    out = ms[0]
    for m in ms[1:]:
        out = sp.kronecker_product(out, m)
    return out


@lru_cache(None)
def gammas():
    G = []
    for k in range(5):
        pre = [s3] * k
        post = [s0] * (4 - k)
        G.append(kron(*(pre + [s1] + post)))
        G.append(kron(*(pre + [s2] + post)))
    return tuple(G)


@lru_cache(None)
def gamma11():
    G = gammas()
    P = sp.eye(32)
    for g in G:
        P = P * g
    return (-I) ** 5 * P


@lru_cache(None)
def chiral_bases():
    """columns: basis of Sigma (+1) and Sigma^* (-1) of Gamma11 (diagonal here)."""
    g11 = gamma11()
    plus = [i for i in range(32) if g11[i, i] == 1]
    minus = [i for i in range(32) if g11[i, i] == -1]
    assert all(g11[i, j] == 0 for i in range(32) for j in range(32) if i != j)
    return plus, minus


@lru_cache(None)
def Cmat():
    """C with C Gamma_M = Gamma_M^T C for all M (solved once by Cmat_solve(), cached in Cmat_cache.json)."""
    import json, os
    f = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Cmat_cache.json')
    if os.path.exists(f):
        d = json.load(open(f))
        C = sp.zeros(32, 32)
        for k, v in d.items():
            i, j = map(int, k.split(','))
            C[i, j] = sp.sympify(v)
        G = gammas()
        assert all((C * g - g.T * C).is_zero_matrix for g in G)
        return C
    return Cmat_solve()


def Cmat_solve():
    G = gammas()
    cs = sp.symbols('c0:1024')
    C = sp.Matrix(32, 32, cs)
    eqs = []
    for g in G:
        eqs += list(C * g - g.T * C)
    sol = sp.solve(eqs, cs, dict=True)[0]
    Cs = C.subs(sol)
    free = sorted(Cs.free_symbols, key=lambda s: int(str(s)[1:]))
    assert len(free) == 1, free
    return Cs.subs(free[0], 1)


def blocks():
    """rho(e_M) as maps Sigma->Sigma^* (R) and Sigma^*->Sigma (Rs), 16x16 in the chiral bases; pairing P16 with
    (q1,q2) = q1^T P16 q2 for q1 in Sigma, q2 in Sigma^*."""
    G = gammas()
    plus, minus = chiral_bases()
    C = Cmat()
    R = [sp.Matrix(16, 16, lambda a, b: g[minus[a], plus[b]]) for g in G]
    Rs = [sp.Matrix(16, 16, lambda a, b: g[plus[a], minus[b]]) for g in G]
    P16 = sp.Matrix(16, 16, lambda a, b: C[plus[a], minus[b]])
    Pss = sp.Matrix(16, 16, lambda a, b: C[plus[a], plus[b]])
    return R, Rs, P16, Pss


def verify():
    out = {}
    G = gammas()
    ok = all((G[a] * G[b] + G[b] * G[a] - (2 if a == b else 0) * sp.eye(32)).is_zero_matrix for a in range(10) for b in range(10))
    out['Cl(10) relations'] = ok
    out['Gamma11^2=1'] = (gamma11() ** 2 - sp.eye(32)).is_zero_matrix
    R, Rs, P16, Pss = blocks()
    out['C pairs Sigma with Sigma^* only (C restricted to Sigma x Sigma = 0)'] = Pss.is_zero_matrix
    out['pairing Sigma x Sigma^* nondegenerate'] = P16.det() != 0
    # (rho(v)q1, q2) = (q1, rho(v)q2) for q1,q2 in Sigma: (R q1)^T P16^T ... use the 32-dim form
    C = Cmat()
    sym = all(((C * g).T - (C * g)).is_zero_matrix for g in G)
    out['C Gamma_M symmetric (Gamma symmetric)'] = sym
    out['C symmetric'] = (C.T - C).is_zero_matrix
    return out


def Gamma(q1, q2):
    """Gamma(q1,q2)^M for q1,q2 in Sigma (16-vectors): (rho(e_M)q1, q2) = (R_M q1)^T C_{-,+} q2 ."""
    G = gammas()
    plus, minus = chiral_bases()
    C = Cmat()
    out = []
    for g in G:
        psi = sp.zeros(32, 1)
        chi = sp.zeros(32, 1)
        for a in range(16):
            psi[plus[a]] = q1[a]
            chi[plus[a]] = q2[a]
        out.append(sp.expand(((g * psi).T * C * chi)[0, 0]))
    return out


if __name__ == '__main__':
    for k, v in verify().items():
        print(k, v)
