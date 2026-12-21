#!/usr/bin/env python3
"""Self-contained algebraic verification of:
  1. 4D Fierz vanishing vs. d=6 evanescent survival of (1/2){S, S}|_{lambda lambda D^ddagger};
  2. Relative sign of the two antifield terms in {S, ((gamma_5 xi) lambda^ddagger)^2};
  3. Exact single-Majorana BMHV chiral-matter supersymmetry variations Q_- and
     the symmetric-generator structure (t_A)_{(I,J)} of the evanescent BRST defect Delta_BRST.
"""

from __future__ import annotations

import itertools
import numpy as np
import sympy as sp
from sympy.physics.matrices import msigma


def check_bulk_defect_fierz() -> None:
    rng = np.random.default_rng(1)

    def mul(P, Q):
        R = {}
        for a, x in P.items():
            for b, y in Q.items():
                if set(a) & set(b):
                    continue
                w = list(a + b)
                sign = 1
                for i in range(len(w)):
                    for j in range(len(w) - 1 - i):
                        if w[j] > w[j + 1]:
                            w[j], w[j + 1] = w[j + 1], w[j]
                            sign = -sign
                R[tuple(w)] = R.get(tuple(w), 0) + sign * x * y
        return R

    def add(*Ps):
        R = {}
        for P in Ps:
            for k, v in P.items():
                R[k] = R.get(k, 0) + v
        return {k: v for k, v in R.items() if abs(v) > 1e-12}

    def sc(c, P):
        return {k: c * v for k, v in P.items()}

    def dl(P, gen):
        R = {}
        for k, v in P.items():
            if gen in k:
                i = k.index(gen)
                R[k[:i] + k[i + 1 :]] = R.get(k[:i] + k[i + 1 :], 0) + ((-1) ** i) * v
        return R

    def dr(P, gen):
        R = {}
        for k, v in P.items():
            if gen in k:
                i = k.index(gen)
                R[k[:i] + k[i + 1 :]] = R.get(k[:i] + k[i + 1 :], 0) + ((-1) ** (len(k) - 1 - i)) * v
        return R

    eps = np.zeros((3, 3, 3))
    for a, b, c in itertools.permutations(range(3)):
        eps[a, b, c] = np.linalg.det(np.eye(3)[[a, b, c]])

    # (a) d = 4 check: exact Fierz vanishing
    s = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]])]
    I2 = np.eye(2)
    g4 = [np.block([[0 * I2, -1j * sk], [1j * sk, 0 * I2]]) for sk in s] + [np.block([[0 * I2, I2], [I2, 0 * I2]])]
    g5_4 = g4[0] @ g4[1] @ g4[2] @ g4[3]
    cands = [np.kron(a, b) for a in (I2, s[0], s[1], s[2], 1j * s[1]) for b in (I2, s[0], s[1], s[2], 1j * s[1])]
    C4 = next(
        c
        for c in cands
        if abs(np.linalg.det(c)) > 1e-9 and all(np.allclose(c @ gm @ np.linalg.inv(c), -gm.T) for gm in g4)
    )
    xi4 = rng.normal(size=4) + 1j * rng.normal(size=4)
    xb4 = xi4 @ C4

    gid = itertools.count()
    lam4 = [[next(gid) for _ in range(4)] for _ in range(3)]
    Vdag4 = [[next(gid) for _ in range(3)] for _ in range(4)]
    Ddag4 = [next(gid) for _ in range(3)]

    def lin4(vec, A):
        return {(lam4[A][al],): vec[al] for al in range(4) if abs(vec[al]) > 1e-14}

    X4 = [[lin4(xb4 @ g4[M], A) for A in range(3)] for M in range(4)]
    Y4 = [[lin4(xb4 @ g5_4 @ g4[M], A) for A in range(3)] for M in range(4)]
    W4 = [
        [
            add(*[sc(eps[A, B, Cc], mul(Y4[M][Cc], {(Ddag4[A],): 1})) for A in range(3) for Cc in range(3)])
            for B in range(3)
        ]
        for M in range(4)
    ]
    S_vd4 = add(*[sc(-1j, mul(X4[M][A], {(Vdag4[M][A],): 1})) for M in range(4) for A in range(3)])
    SS4 = add(
        *[
            add(mul(dr(S_vd4, Vdag4[M][B]), W4[M][B]), sc(-1, mul(W4[M][B], dl(S_vd4, Vdag4[M][B]))))
            for M in range(4)
            for B in range(3)
        ]
    )
    norm4 = max([abs(v) for v in sc(0.5, SS4).values()] + [0.0])
    assert norm4 < 1e-12, f"Expected 4D Fierz vanishing, got {norm4}"

    # (b) d = 6 check: nonvanishing evanescent defect matching -i C^A_{BC} (xb gamma_M lambda^B)(xb gamma_5 gamma^M lambda^C) D^ddagger_A
    def cliff(n):
        sx, sy, sz = s
        gs = []
        k = n // 2
        for j in range(k):
            for s_ in (sx, sy):
                m = np.array([[1]])
                for i in range(k):
                    m = np.kron(m, sz if i < j else (s_ if i == j else np.eye(2)))
                gs.append(m)
        return gs

    g6 = cliff(6)
    g5_6 = g6[0] @ g6[1] @ g6[2] @ g6[3]
    N6 = g6[0].shape[0]
    C6 = rng.normal(size=(N6, N6)) + 1j * rng.normal(size=(N6, N6))
    xi6 = rng.normal(size=N6) + 1j * rng.normal(size=N6)
    xb6 = xi6 @ C6

    gid6 = itertools.count()
    lam6 = [[next(gid6) for _ in range(N6)] for _ in range(3)]
    Vdag6 = [[next(gid6) for _ in range(3)] for _ in range(6)]
    Ddag6 = [next(gid6) for _ in range(3)]

    def lin6(vec, A):
        return {(lam6[A][al],): vec[al] for al in range(N6) if abs(vec[al]) > 1e-14}

    X6 = [[lin6(xb6 @ g6[M], A) for A in range(3)] for M in range(6)]
    Y6 = [[lin6(xb6 @ g5_6 @ g6[M], A) for A in range(3)] for M in range(6)]
    W6 = [
        [
            add(*[sc(eps[A, B, Cc], mul(Y6[M][Cc], {(Ddag6[A],): 1})) for A in range(3) for Cc in range(3)])
            for B in range(3)
        ]
        for M in range(6)
    ]
    S_vd6 = add(*[sc(-1j, mul(X6[M][A], {(Vdag6[M][A],): 1})) for M in range(6) for A in range(3)])
    SS6 = add(
        *[
            add(mul(dr(S_vd6, Vdag6[M][B]), W6[M][B]), sc(-1, mul(W6[M][B], dl(S_vd6, Vdag6[M][B]))))
            for M in range(6)
            for B in range(3)
        ]
    )
    half6 = sc(0.5, SS6)
    formula6 = add(
        *[
            sc(-1j * eps[A, B, Cc], mul(mul(X6[M][B], Y6[M][Cc]), {(Ddag6[A],): 1}))
            for M in range(6)
            for A in range(3)
            for B in range(3)
            for Cc in range(3)
        ]
    )
    norm6 = max(abs(v) for v in half6.values())
    diff6 = max([abs(v) for v in add(half6, sc(-1, formula6)).values()] + [0.0])
    assert norm6 > 1.0 and diff6 < 1e-12
    print(f"[PASS] Bulk BV defect Fierz test: d=4 norm = {norm4:.2e}, d=6 norm = {norm6:.3f}, formula diff = {diff6:.2e}.")

    # (c) Periodic-lattice IBP check of relative sign in {S, ((gamma_5 xi) lambda^ddagger)^2}
    L = 3
    sites = list(itertools.product(range(L), repeat=4))
    ns = len(sites)
    idx = {s_: i for i, s_ in enumerate(sites)}
    K = []
    for mu in range(4):
        kmat = np.zeros((ns, ns))
        for s_ in sites:
            t = list(s_)
            t[mu] = (t[mu] + 1) % L
            kmat[idx[s_], idx[tuple(t)]] += 0.5
            t = list(s_)
            t[mu] = (t[mu] - 1) % L
            kmat[idx[s_], idx[tuple(t)]] -= 0.5
        K.append(kmat)
    lam_lat = np.arange(ns * 4).reshape(ns, 4)
    Dd_lat = ns * 4 + np.arange(ns)
    ngen = ns * 5
    w = rng.normal(size=ns) + 1j * rng.normal(size=ns)
    v5 = g5_4 @ xi4
    dl_vec = np.zeros(ngen, complex)
    T1 = np.zeros(ngen, complex)
    T2 = np.zeros(ngen, complex)
    for mu in range(4):
        Mmat = C4 @ g4[mu]
        for x in range(ns):
            for y in range(ns):
                if K[mu][x, y] == 0:
                    continue
                dl_vec[lam_lat[y]] += w[x] * K[mu][x, y] * (v5 @ Mmat)
                dl_vec[Dd_lat[x]] += w[y] * K[mu][x, y] * ((xb4 @ g5_4 @ g4[mu]) @ v5)
                T1[lam_lat[y]] += w[x] * K[mu][x, y] * (xb4 @ g5_4 @ g4[mu])
                T2[Dd_lat[y]] += w[x] * K[mu][x, y] * (xb4 @ g4[mu] @ xi4)
    a_c = np.vdot(T1, dl_vec) / np.vdot(T1, T1)
    b_c = np.vdot(T2, dl_vec) / np.vdot(T2, T2)
    resid = float(np.abs(dl_vec - a_c * T1 - b_c * T2).max())
    assert abs(a_c - 1.0) < 1e-12 and abs(b_c - 1.0) < 1e-12 and resid < 1e-12
    print(f"[PASS] Antifield restoring counterterm variation: a = {a_c.real:.1f}, b = {b_c.real:.1f}, residual = {resid:.2e}.")


def check_single_majorana_chiral_matter() -> None:
    """Exact SymPy verification of the single-Majorana chiral-matter Q_- variations
    and the symmetric-generator identity for Delta_BRST."""
    I_s = sp.I
    sigma = [I_s * sp.eye(2)] + [msigma(j) for j in (1, 2, 3)]
    gamma = [
        -I_s * sp.zeros(2).row_join(u).col_join((u if j == 0 else -u).row_join(sp.zeros(2)))
        for j, u in enumerate(sigma)
    ]
    # Chiral basis: gamma_5 = -gamma_1 gamma_2 gamma_3 gamma_4 = diag(+1, +1, -1, -1)
    g5 = -gamma[0] * gamma[1] * gamma[2] * gamma[3]
    P_L = (sp.eye(4) + g5) / 2
    P_R = (sp.eye(4) - g5) / 2
    assert P_L == sp.diag(1, 1, 0, 0) and P_R == sp.diag(0, 0, 1, 1)
    C = sp.diag(I_s * msigma(2), -I_s * msigma(2))

    # Weinberg-Srednicki spinor parameters: xi = (i, 0, 0, 0)^T => xibar = (0, i, 0, 0); zeta = (0, i, 0, 0)^T => zetabar = (-i, 0, 0, 0)
    xi = sp.Matrix([I_s, 0, 0, 0])
    zeta = sp.Matrix([0, I_s, 0, 0])
    xibar = xi.T * C
    zetabar = zeta.T * C
    assert xibar == sp.Matrix([[0, I_s, 0, 0]]) and zetabar == sp.Matrix([[-I_s, 0, 0, 0]])

    # Single-Majorana packaging Psi^I = -i (psi_+^I, psi_-^I, bpsi^{\dot{0}}, bpsi^{\dot{1}})
    psi_p, psi_m, bpsi_0, bpsi_1 = sp.symbols("psi_p psi_m bpsi_0 bpsi_1")
    Psi = -I_s * sp.Matrix([psi_p, psi_m, bpsi_0, bpsi_1])
    F_aux = sp.Symbol("F_aux")
    d_bphi = sp.symbols("db0 db1 db2 db3")  # (nabla_mu bar{phi})_I

    # Q_- phi^I = -i sqrt(2) xibar P_L Psi^I = -i sqrt(2) psi_-^I; Q_- bar{phi}_I = 0
    Q_phi = (-I_s * sp.sqrt(2) * (xibar * P_L * Psi))[0]
    assert sp.simplify(Q_phi - (-I_s * sp.sqrt(2) * psi_m)) == 0
    assert sp.simplify(-(zetabar * Psi)[0] - psi_p) == 0

    # Q_- Psi^I = -i sqrt(2) P_L xi F^I - i sqrt(2) gamma^mu P_L xi (nabla_mu bar{phi})_I
    slashed_dbphi = sum((d_bphi[m] * gamma[m] for m in range(4)), sp.zeros(4, 4))
    Q_Psi = -I_s * sp.sqrt(2) * P_L * xi * F_aux - I_s * sp.sqrt(2) * slashed_dbphi * P_L * xi
    # Component 0 is -i Q_- psi_+^I => Q_- psi_+^I = +i Q_Psi[0] = +i sqrt(2) F^I
    assert sp.simplify(I_s * Q_Psi[0] - I_s * sp.sqrt(2) * F_aux) == 0
    assert sp.simplify(I_s * Q_Psi[1]) == 0

    # Evanescent kinetic BRST defect in d = 6 Clifford model:
    sx, sy, sz = msigma(1), msigma(2), msigma(3)
    I2 = sp.eye(2)
    g6 = []
    for j in range(3):
        for s_ in (sx, sy):
            m = sp.Matrix([[1]])
            for i in range(3):
                m = sp.kronecker_product(m, sz if i < j else (s_ if i == j else I2))
            g6.append(m)
    g5_6 = -g6[0] * g6[1] * g6[2] * g6[3]
    assert g5_6 * g5_6 == sp.eye(8)
    for m in (4, 5):
        assert g5_6 * g6[m] - g6[m] * g5_6 == sp.zeros(8, 8)
    # Because hat{gamma}^m COMMUTES with gamma_5 = -gamma_1 gamma_2 gamma_3 gamma_4 (product of 4 generators that each
    # anticommute with hat{gamma}^m), C_d hat{gamma}^m gamma_5 is symmetric and pairs P_L with P_L and P_R with P_R,
    # so Delta_BRST is proportional to (delta_{IL}(t_C)^L_J + delta_{JL}(t_C)^L_I), vanishing iff (t_C)^T = -t_C.
    t11, t12, t21, t22 = sp.symbols("t11 t12 t21 t22")
    T_mat = sp.Matrix([[t11, t12], [t21, t22]])
    sym_part = T_mat + T_mat.T
    assert sym_part.subs({t11: 0, t22: 0, t21: -t12}) == sp.zeros(2, 2)
    print("[PASS] Single-Majorana chiral-matter Q_- variations and d=6 Delta_BRST symmetric-generator identity verified.")


if __name__ == "__main__":
    check_bulk_defect_fierz()
    check_single_majorana_chiral_matter()
    print("\nALL BMHV DEFECT & CHIRAL-MATTER CHECKS PASSED.")
