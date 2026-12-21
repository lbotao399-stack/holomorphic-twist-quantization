"""Physical short heat factors and independent shifted Gaussian moments."""

import sys
from pathlib import Path
from math import factorial
import sympy as s

from radial import Edge, Word, finite, q, zero

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage45"))
from lines import Q, seg, t  # noqa: E402


def check():
    assert tuple(Q) == q
    v = s.symbols("p1:5")
    p2 = sum(a * a for a in v)
    neg = tuple(-a for a in v)
    heat = Edge(neg)
    scalar = Edge(zero, 1)
    shift = Edge(neg, 1)
    uncut = Word(1, 0, (scalar, heat))
    local = finite([uncut, Word(-1, 0, (scalar,))])
    assert s.expand(local + 3 * p2 / 8) == 0
    # Epsilon times the two endpoints. The B insertion also has an
    # unintegrated endpoint. The subtracted term is the K (zero-time) contact.
    boundary = finite([Word(1, 1, (Edge(), heat))])
    double = finite(
        [
            Word(-1, 0, (scalar, heat)),
            Word(-1, 1, (Edge(), heat)),
            Word(1, 0, (scalar,)),
            Word(1, 1, (Edge(),)),
        ]
    )
    assert s.expand(double + boundary + local) == 0
    assert s.expand(boundary + p2 / 8) == 0
    d, M, G, K, P, B, R = next(seg("chiral"))
    n = s.I * s.sqrt(2)
    q2 = sum(a * a for a in q)
    assert (M[:, 10].T * K)[0] == n
    assert s.expand((M[:, 10].T * P)[2] + q2) == 0
    assert s.expand(B[4, 2] + n * q2 / 2) == 0
    assert P[4, 0] == 1 - t and R[4, 0] == 1
    transport = 2 * R[4, 0] * P[4, 0] * finite([Word(1, 1, (scalar, heat))])
    assert s.integrate(transport, (t, 0, 1)) == s.Rational(1, 2)
    print("physical chiral pair: -R=-p^2/8, K B=p^2/2, total 3p^2/8")
    print("bar_phi^2: integrated gauge generator on the W Hessian 1/2")
    hol = -d["GH"].T * K
    contact = -d["h"].T * K
    assert contact[3, 7] == -s.Rational(1, 3)
    incoming = hol[14, 4]
    assert s.expand(incoming - (q[0] + s.I * q[3]) / s.sqrt(2)) == 0
    mixed = finite([Word(incoming, 0, (scalar, heat)), Word(-incoming, 0, (scalar,))])
    route = incoming.xreplace(dict(zip(q, v))) - incoming
    # l=q-p on the propagator, q on the heat. Incoming momentum p-q.
    new = finite([Word(route, 0, (shift, Edge())), Word(-route, 0, (shift,))])
    assert s.expand(new - mixed) == 0
    coeff = contact[3, 7] * mixed
    assert s.expand(coeff - p2 * (v[0] + s.I * v[3]) / (36 * s.sqrt(2))) == 0
    pure = contact[3, 7] ** 2 * finite([Word(1, 0, (Edge(), heat))])
    assert s.expand(pure - p2**2 / 288) == 0
    print("mixed contact: p^2 (p1+i p4)/(36 sqrt(2)), both momentum routings")
    print("two auxiliary contacts: (p^2)^2/288")
    # A null jet kills every trace of two differentiated momenta.
    p = s.Symbol("p")
    for j in range(9):
        ray = (q[0] + s.I * q[1]) ** j
        exact = -(p ** (j + 2)) * (
            s.Rational(1, 2 ** (j + 1) * (j + 1))
            - s.Rational(1, 2 ** (j + 2) * (j + 2))
        )
        test = finite(
            [Word(ray, 0, (scalar, Edge((-p, 0, 0, 0)))), Word(-ray, 0, (scalar,))]
        )
        assert s.expand(test - exact) == 0
    # Several heat rates including a logarithmic moment.
    for m in range(1, 9):
        a = Edge(zero, 2, m)
        assert (
            s.expand_log(
                finite([Word(1, 0, (a, heat)), Word(-1, 0, (a,))])
                - s.log(s.Rational(m, m + 1)),
                force=True,
            )
            == 0
        )
        for j in range(1, 7):
            assert finite([Word(q2**j, j, (a,))]) == s.Rational(factorial(j - 1), m**j)
    for bad in [(Edge(zero, 2),), (Edge(zero, 2, 0),)]:
        try:
            finite([Word(1, 0, bad)])
        except ValueError:
            continue
        raise AssertionError("An unpaired contact was accepted")
    print(
        "null jets 0..8, eight logarithmic differences, 48 power moments; unpaired terms rejected"
    )


if __name__ == "__main__":
    check()
