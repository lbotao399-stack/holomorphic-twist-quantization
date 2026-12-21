"""The rigid covariance test on all component pairs in sterile BMHV."""

import sympy as sp
from spin import MD
from vertices import CV, MM, vertices

q = sp.symbols("q:4")
hat = sp.Symbol("hatq2")
bar = sum(k * k for k in q)
d = bar + hat
p = sum((k * g for k, g in zip(q, CV.SIG, strict=True)), sp.zeros(2))
slash = sum((k * g for k, g in zip(q, CV.GAMMA, strict=True)), sp.zeros(4))
I = sp.I
root = sp.sqrt(2)
order = ("phi", "phibar", "psi+", "psi-", "psib1", "psib2", "F", "Fbar")
parity = sp.diag(1, 1, -1, -1, -1, -1, 1, 1)


def variation(x):
    y = CV.EPS_DOWN * x
    R = sp.zeros(8)
    R[0, 2:4] = -I * root * x.T
    R[2:4, 6] = -I * root * y
    R[4:6, 1] = I * root * p.T * x
    R[7, 4:6] = -I * root * x.T * p * CV.EPS_UP
    assert (R * R).applyfunc(sp.expand) == sp.zeros(8)
    return R


def covariance(paired):
    # Each entry is multiplied by the full q^2.
    C = sp.zeros(8)
    C[0, 1] = C[1, 0] = 1
    C[2:6, 2:6] = (-I * slash * CV.C4.inv()).applyfunc(sp.expand)
    assert C[2:4, 4:6] == -p
    C[6, 7] = C[7, 6] = -bar if paired else -d
    return C


def ward(R, C):
    reverse = R.xreplace({k: -k for k in q})
    return (R * C + parity * C * reverse.T).applyfunc(sp.expand)


def nonzero(M):
    return {
        (order[i], order[j]): M[i, j] for i in range(8) for j in range(8) if M[i, j]
    }


def components():
    vertices()
    x = CV.XI
    R = variation(x)
    assert sp.Matrix(MM.R_PHI).applyfunc(sp.nsimplify).T * root == R[0, 2:6]
    assert sp.Matrix(MM.V_F).applyfunc(sp.nsimplify) * root == R[2:6, 6]
    for i in range(4):
        M = sp.Matrix(MD.GAM[i]).applyfunc(sp.nsimplify)
        xi = sp.Matrix(MM.XI_PHI).applyfunc(sp.nsimplify)
        fb = sp.Matrix(MM.XI_FB).applyfunc(sp.nsimplify)
        assert (M * xi * I * root).applyfunc(sp.expand) == R[2:6, 1].diff(q[i])
        assert (fb.T * CV.C4 * M * I * root).applyfunc(sp.expand) == R[7, 2:6].diff(
            q[i]
        )
    ordinary = ward(R, covariance(False))
    assert nonzero(ordinary) == {
        ("psi+", "Fbar"): -I * root * hat,
        ("Fbar", "psi+"): -I * root * hat,
    }
    print("q^2 times ordinary Ward defect", nonzero(ordinary))
    xi = sp.Matrix(sp.symbols("xi1 xi2"))
    W = variation(xi)
    assert not nonzero(ward(W, covariance(True)))
    print(
        "paired Ward defect, arbitrary chiral ghost", nonzero(ward(W, covariance(True)))
    )
    # Contract the hat vector with its metric before continuing its dimension.
    assert sp.expand(-d + hat) == -bar
    print("paired auxiliary numerator", -bar)
    print("checked", len(order) ** 2, "ordered component pairs")


if __name__ == "__main__":
    components()
