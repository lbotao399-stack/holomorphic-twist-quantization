"""Exact Clifford, four-dimensional, and momentum-space BMHV checks for the Stage 40 calculation."""

from itertools import combinations, product
import sympy as sp
from sympy.physics.matrices import msigma

ii, rt = sp.I, sp.sqrt(2)
eye, Z, M, kron = sp.eye, sp.zeros, sp.Matrix, sp.kronecker_product
sig = [ii * eye(2)] + [msigma(j) for j in range(1, 4)]
bs = [sig[0]] + [-a for a in sig[1:]]
e = ii * msigma(2)
C = sp.diag(e, -e)
G = [
    -ii * sp.BlockMatrix([[Z(2), s], [b, Z(2)]]).as_explicit() for s, b in zip(sig, bs)
]
G5 = sp.diag(1, 1, -1, -1)
xi = M([-1, 0, 0, 0])
row = xi.T * C
pl = (eye(4) + G5) / 2


def check(x):
    if isinstance(x, sp.MatrixBase):
        assert x.applyfunc(sp.expand) == Z(*x.shape), str(x)
    else:
        assert sp.expand(x) == 0, str(x)


def dot(A, v):
    return sum((a * z for a, z in zip(A, v)), Z(*A[0].shape))


def spin(a, b):
    return -ii * (a * b - b * a) / 4


def physical():
    assert -G[0] * G[1] * G[2] * G[3] == G5
    for r, s in product(range(4), repeat=2):
        check(G[r] * G[s] + G[s] * G[r] - 2 * (r == s) * eye(4))
        check(C * G[r] - (C * G[r]).T)
    F = Z(4)
    x = sp.symbols("F01 F02 F03 F12 F13 F23")
    for (a, b), v in zip(combinations(range(4), 2), x):
        F[a, b], F[b, a] = v, -v
    f = sum(
        (sig[a] * e * sig[b].T * F[a, b] / 2 for a, b in product(range(4), repeat=2)),
        Z(2),
    )
    sf = sum((spin(G[a], G[b]) * F[a, b] for a, b in product(range(4), repeat=2)), Z(4))
    D = sp.Symbol("D")
    check(-sf * xi + G5 * xi * D - M([-D + ii * f[0, 1], ii * f[1, 1], 0, 0]))
    check(
        sum(z * z for z in x) / 2
        - f.det() / 2
        + x[0] * x[5]
        - x[1] * x[4]
        + x[2] * x[3]
    )
    # Bispinor soldering, and tensor controlling the covariant integration by parts.
    lam = M(sp.symbols("lp lm bp bm"))
    col = lam[:2, :].col_join(-e * lam[2:, :])
    v = dot(sig, [(-ii * row * g * col)[0] for g in G])
    check(v - M([[-2 * lam[2], -2 * lam[3]], [0, 0]]))
    p = sp.symbols("p0:4")
    check(
        (row * G5 * dot(G, p) * col)[0] + ii * (dot(sig, p)[1, :] * e * lam[2:, :])[0]
    )
    J = M(4, 4, lambda a, b: (sig[a] * e * sig[b].T)[0, 1])
    check((J + J.T) / 2 + eye(4))
    check(sum(J[a, b] * F[a, b] / 2 for a, b in product(range(4), repeat=2)) - f[0, 1])
    # Use literal C, xi, Psi in Paper I s09:eq:var. No inferred Weyl conventions.
    psi = ii * col
    F0 = sp.Symbol("F")
    V = rt * pl * xi * F0 + rt * dot(G, p) * pl * xi
    check((-rt * row * pl * psi)[0] - ii * rt * lam[1])
    check(V[:2, :] / ii - M([ii * rt * F0, 0]))
    check((-e) * V[2:, :] / (-ii) + rt * dot(sig, p)[1, :].T)
    check(
        (-rt * row * pl * dot(G, p) * psi)[0]
        + rt * (dot(sig, p)[1, :] * e * lam[2:, :])[0]
    )
    check((2 * ii * row * pl * col)[0] + 2 * ii * lam[1])
    print(
        "4D Clifford, soldering, curvature, topological density, covariant IBP: exact"
    )
    print(
        "I minus III on phi, barpsi, gauge part of barF: +2*i*sqrt(2), -2*sqrt(2), -2*(1+i)"
    )


def hats():
    # Finite representation tests only. No replacement of the DR trace by a matrix dimension.
    H = [
        kron(msigma(2), eye(2)),
        kron(msigma(3), msigma(2)),
        kron(msigma(1), msigma(2)),
    ]
    u = eye(4)[:, 0]
    for j, k in product(range(3), repeat=2):
        check(H[j].T + H[j])
        check(H[j] * H[k] + H[k] * H[j] - 2 * (j == k) * eye(4))
        check((u.T * H[j] * H[k] * u)[0] - int(j == k))
        check(u.T * spin(H[j], H[k]) * u)
    gamma = [kron(a, eye(4)) for a in G] + [kron(G5, a) for a in H]
    b = kron(G5, eye(4))
    r = kron(row, u.T)
    z = kron(xi, u)
    P = kron(eye(4), u)
    q = sp.symbols("q0:7")
    for a in gamma:
        check(r * a * z)
    for j, k in combinations(range(7), 2):
        if k >= 4:
            check(P.T * spin(gamma[j], gamma[k]) * z)
    # Linear full component Q at a general symbol (the derivative itself is q here).
    # Even columns = (V_M,D); odd columns = lambda. Compute Q^2 by multiplication.
    even = M.vstack(*[-ii * r * a for a in gamma], r * b * dot(gamma, q))
    odd = M.hstack(
        *[
            -2 * sum((spin(gamma[j], a) * q[j] for j in range(7)), Z(16)) * z
            for a in gamma
        ],
        b * z,
    )
    q2 = P.T * odd * even
    check(q2[0, :] - kron(M([[0, 1, 0, 0]]), u.T * dot(H, q[4:])))
    check(q2[1:, :])
    check((even * odd)[:7, :])
    check(q2 * P)
    assert q2 != Z(4, 16)
    # Gamma^r Gamma^[m Gamma^n] on u has a nonzero three-form; curl Bianchi kills its derivative.
    assert (u.T * H[0] * H[1] * H[2] * u)[0] != 0
    V = sp.symbols("V0:3")
    check(
        sum(
            (u.T * H[j] * spin(H[k], H[s]) * u)[0]
            * q[4 + j]
            * (q[4 + k] * V[s] - q[4 + s] * V[k])
            for j, k, s in product(range(3), repeat=3)
        )
    )
    # Non-abelian curvature coefficient for arbitrary hat-spinor inputs in this representation.
    # Different colours are distinct odd slots, in minus,plus order.
    tensor = sum(((u.T * a).T * (u.T * a) for a in H), Z(4))
    assert tensor[2, 2] == -1
    print(
        "Full vector Q^2 on the projected spinor: (+Gamma^m partial_m lambda_-,0,0,0)"
    )
    print("Three hat generators: projected Fierz obstruction nonzero; curl term zero")
    cubic_defect(kron(C, eye(4)), gamma, r, H, u)
    lf(gamma, H, u, P, q, z, r)


def cubic_defect(Cd, gamma, row, H, u):
    """Differentiate the complete cubic master defect in the projected minus direction.

    Keep one g*C_ABC and two different Grassmann colour slots. Polarization on
    X=e_- tensor u, Y=e_- tensor e_j and Z=e_+ tensor e_k already fixes the
    monomial lambda_-^B lambda_+^C. Both the antisymmetric structure tensor
    and the three odd factors change sign under permutations.
    """
    from itertools import permutations

    def col(a, v):
        return kron(eye(4)[:, a], v)

    first = col(1, u)
    coeff = Z(4)
    # -2i from {Delta,2i lambda^dagger}, -i/2 from Delta_SUSY.
    for j, k in product(range(4), repeat=2):
        vectors = (first, col(1, eye(4)[:, j]), col(0, eye(4)[:, k]))
        for a, b, c in permutations(range(3)):
            for gmat in gamma:
                coeff[j, k] += (vectors[a].T * Cd * gmat * vectors[c])[0] * (
                    row * gmat * vectors[b]
                )[0]
    predicted = 2 * sum(((u.T * gm).T * (u.T * gm) for gm in H), Z(4))
    check(coeff - predicted)
    assert coeff != Z(4)
    print(
        "Cubic master defect differentiated in the projected minus direction: 16 coefficients"
    )


def lf(gamma, H, u, P, q, z, r):
    """Hessian K(q); each matrix called cov below represents q^2 times the covariance / hbar."""
    p2 = sum(x * x for x in q[:4])
    h2 = sum(x * x for x in q[4:])
    q2 = p2 + h2
    Cd = kron(C, eye(4))
    inverse = Cd.inv()
    K = dot(gamma, q)
    B = dot(gamma[4:], q[4:])
    check(K * K - q2 * eye(16))
    check(B * K - h2 * eye(16) - B * dot(gamma[:4], q[:4]))
    check(P.T * B * K * P - h2 * eye(4))
    check((B * dot(gamma[:4], q[:4])) ** 2 + h2 * p2 * eye(16))
    # Momentum-dependent Hessian of (lambda, c, cprime), antighost at -q.
    kin = Z(18)
    cov = Z(18)
    kin[:16, :16] = ii * Cd * K
    kin[17, :16] = r * K
    kin[:16, 17] = (r * K).T
    kin[16, 17] = -q2
    kin[17, 16] = q2
    cov[:16, :16] = -ii * K * inverse
    cov[:16, 16] = -ii * z
    cov[16, :16] = ii * z.T
    cov[17, 16] = -1
    cov[16, 17] = 1
    flip = {x: -x for x in q}
    check(kin + kin.xreplace(flip).T)
    check(kin * cov - q2 * eye(18))
    check(cov * kin - q2 * eye(18))
    check(cov + cov.xreplace(flip).T)
    mcov = ii * K * inverse
    check((-ii * Cd * K) * mcov - q2 * eye(16))
    print(
        "Full gaugino/ghost Hessian and matter inverse: exact left/right vector identities"
    )

    # Rows evaluate Fourier coefficients at q. Second endpoint always uses -q.
    def wick(x, A, y):
        return sp.expand((x * A * y.xreplace(flip).T)[0])

    def r18(x):
        return x.row_join(Z(1, 2))

    ghost, antighost = eye(18)[16, :], eye(18)[17, :]
    lp, lm = r18(P.T[0, :]), r18(P.T[1, :])
    eta = u.T * dot(H, q[4:])
    E_D = -ii * r18(kron(M([[0, 1, 0, 0]]), eta))
    E_f = 2 * r18(kron(M([[1, 0, 0, 0]]), eta))
    check(wick(lp, cov, E_D) - h2)
    check(wick(E_f, cov, lm) - 2 * ii * h2)
    k = ii * dot(sig, q[:4])
    kplus = e * k[0, :].T
    kminus = e * k[1, :].T
    V = [M(2, 4, lambda j, mu: sig[mu][i, j]) for i in range(2)]
    fpp = k[0, :] * e * V[0]
    fmm = k[1, :] * e * V[1]
    fpm = (k[0, :] * e * V[1] + k[1, :] * e * V[0]) / 2
    check(wick(fpp, eye(4), fmm) - 2 * p2)
    check(wick(fpm, eye(4), fpm) + p2)
    check(-q2 - wick(fpm, eye(4), fpm) + h2)
    check(-wick(E_f, cov, lm) / 4 - ii * wick(fpp, eye(4), fmm) / 4 + ii * q2 / 2)
    check((k[0, :] * kminus)[0] - p2)
    print("q^2/hbar times <D'D'> = -hat q^2, <lambda_+ E(D)> = +hat q^2")
    print(
        "q^2/hbar times <E(f_tilde) lambda_-> = 2*i*hat q^2; total b-lambda contact = -i*hbar/2"
    )

    # Component graph of the actual transformed LF fermion. Include the derivative
    # of D=D'+i f_+- in the chain rule. Compare the rows before any Wick pairing.
    def coeffs(x, syms):
        return M([[sp.diff(x, y) for y in syms]])

    # Recover the two bispinor coordinate rows from a free Cartesian vector.
    sigma_to_cart = M(4, 4, lambda mu, j: -bs[mu][j % 2, j // 2] / 2)
    check(M.vstack(*V) * sigma_to_cart - eye(4))
    w = sp.symbols("vp0 vp1 vm0 vm1")
    Vq = sigma_to_cart * M(w)
    # Terms of Psi_LF - Psi_tw at fields V(-q) times c'(q),lambda_+(q).
    anti = ii * (M(q[:4]).T * Vq)[0]
    lam = ii * (fpm.xreplace(flip) * Vq)[0]
    check(coeffs(anti, w[2:]).T - kplus / 2)
    check(coeffs(lam, w[2:]).T - ii * kplus / 2)
    for a in range(2):
        b1 = -kplus[a] * (antighost + ii * lp) / 8
        b0 = -fpp / 4
        c1 = (e * V[1])[a, :] / 2
        check(wick(ghost, cov, b1) - kplus[a] / 4)
        check(wick(c1, eye(4), b0) - kplus[a] / 4)
        # Psi=(i psi,-i barpsi^up). Both projected at the final endpoints.
        gamma1 = -ii * P.T[2 + a, :] / (2 * rt)
        beta0 = -P.T[0, :] / rt
        check(wick(gamma1, mcov, beta0) + kplus[a] / 4)
        # beta1 = -partial_+^a phi/4. Differentiate with respect to barpsi(-q).
        deriv = (k[0, :] * e)[a] / rt
        check(-deriv - kplus[a] / rt)
        check((deriv / (2 * rt)).xreplace(flip) - kplus[a] / 4)
    print("Four projected LF rows: +1/4, +1/4, +1/4, -1/4 in the stated momentum order")


def finite():
    ep, Delta = sp.symbols("epsilon Delta", positive=True)
    d = 4 - 2 * ep
    # Direct radial integral and angular contraction (d-4)/d.
    raw = (
        (d - 4)
        / d
        * sp.gamma(1 + d / 2)
        * sp.gamma(2 - d / 2)
        / (sp.gamma(d / 2) * sp.gamma(3))
    )
    assert sp.simplify(sp.expand_func(raw + sp.gamma(1 + ep) / 2)) == 0
    expr = -sp.gamma(1 + ep) * Delta ** (-ep) / (2 * (4 * sp.pi) ** (d / 2))
    assert sp.limit(expr, ep, 0) == -1 / (32 * sp.pi**2)
    x, y = sp.symbols("x y")
    assert 2 * sp.integrate(sp.integrate(1, (y, 0, 1 - x)), (x, 0, 1)) == 1
    assert sp.simplify(sp.limit(ep * sp.gamma(3 - d / 2), ep, 0)) == 0
    print("One-loop hatted numerator: finite coefficient -1/(32*pi**2)")


if __name__ == "__main__":
    physical()
    hats()
    finite()
