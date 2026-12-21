"""Read the spinor matrices used for Stage 43 and test both chiral actions."""

from pathlib import Path
import sys
from itertools import product
from sympy import Matrix, eye, zeros, expand, symbols, sqrt, I

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage43/tests"))
from check_full import C, up, down, sigma, gamma, spin, chi  # noqa: E402


def check():
    d = Matrix(symbols("d0:4"))
    p = sum((s * k for s, k in zip(sigma, d)), zeros(2))
    assert expand(p.det() + d.dot(d)) == 0
    # V_mu, lambda_lower, minus bar lambda_upper, D.
    fields = Matrix(symbols("v0:4 l0:4 daux"))
    V = sum((s * k for s, k in zip(sigma, fields[:4])), zeros(2))
    bar = -down * fields[6:8, :]
    f = p * up * V.T
    f = (f + f.T) / 2
    b = p.T * up * V
    b = (b + b.T) / 2

    def equal(a, b):
        assert (a - b).applyfunc(expand) == zeros(*a.shape), (a, b)

    def dot(Q, v):
        return Matrix(v).jacobian(fields) * Q

    variations = []
    matter = []
    for j in range(2):
        x = eye(2)[:, j]
        z = Matrix.vstack(down * x, zeros(2, 1))
        D = zeros(9, 1)
        for i in range(4):
            D[i] = (-I * z.T * C * gamma[i] * fields[4:8, :])[0]
            D[4:8, :] -= (
                2
                * sum((spin(h, i) * d[h] * z for h in range(4)), zeros(4, 1))
                * fields[i]
            )
            D[8] += (z.T * C * chi * gamma[i] * fields[4:8, :])[0] * d[i]
        D[4:8, :] += chi * z * fields[8]
        variations.append(D)

        def act(matrix):
            return matrix.applyfunc(lambda m: dot(D, [m])[0])

        equal(act(V), -2 * down[j, :].T * bar.T)
        equal(D[4:6, :], I * f[:, j] + down[:, j] * fields[8])
        equal(act(bar), zeros(2, 1))
        equal(D[8:9, :], -I * p[j, :] * up * bar)
        equal(act(b), p[j, :].T * bar.T + bar * p[j, :])
        # phi, psi_+, psi_-, F, barphi, barpsi_+, barpsi_-, barF.
        M = zeros(8)
        M[0, 1:3] = -I * sqrt(2) * x.T
        M[1:3, 3] = -I * sqrt(2) * down * x
        M[5:7, 4] = sqrt(2) * p.T * x
        M[7, 5:7] = sqrt(2) * (up * p.T * x).T
        matter.append(M)
    for j, k in product(range(2), repeat=2):
        equal(
            dot(variations[j], variations[k]) + dot(variations[k], variations[j]),
            zeros(9, 1),
        )
        equal(matter[j] * matter[k] + matter[k] * matter[j], zeros(8))
    equal(dot(variations[1], variations[0][4:6, :]), -2 * I * p * up * bar)
    m = zeros(8)
    m[0, 3] = 2
    m[7, 4] = 2 * d.dot(d)
    equal(matter[0] * matter[1], m)
    print(
        "both spin components on off-shell vectors and matter, all anticommutators zero"
    )
    print("Q_- Q_+ on phi, bar F, lambda: 2 F, 2 box bar phi, -2 i div bar lambda")


if __name__ == "__main__":
    check()
