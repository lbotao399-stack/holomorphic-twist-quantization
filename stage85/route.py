"""Check both routes, including their first variations, using the charged block.

Only the bottom matrix in this test is a computed interacting graph.
The similarity matrices are allowed algebraic mixing examples.
"""

from pathlib import Path
import sys
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage43" / "tests"))
import check_transfer as t  # noqa: E402


def test():
    s = t.holomorphic()
    d = t.Series(t.matrix(9, (6, 5, 1), (8, 7, 1)))
    i = t.Series(sp.eye(9)[:, :5])
    p = t.Series(sp.eye(9)[:5, :])
    h = t.Series(d[0].T)
    z = t.Series(sp.zeros(5))
    j = t.Series(sp.eye(9)[:, :3])
    r = t.Series(sp.eye(9)[:3, :])
    q = t.Series(t.matrix(9, (4, 3, 1))) + j * s * r
    u, v, _, _ = t.sources()
    transport = u * (t.unit(9) + v)
    back = transport.inv()
    gauge = u * d * u.inv()
    rigid = u * (q + v * d - d * v) * u.inv()
    total = transport * (d + q) * back
    ig, pg, hg, dg = t.perturb(d, i, p, h, z, gauge - d)
    assert dg == z
    a, b, k, Q = t.perturb(gauge, ig, pg, hg, z, total - gauge)
    assert Q == pg * rigid * ig
    assert (
        Q[1]
        == p[0] * (rigid[1] - gauge[1] * h[0] * q[0] - q[0] * h[0] * gauge[1]) * i[0]
    )
    assert Q != p * rigid * i

    # Make the two free splittings transverse, including a complement
    # attached to a bottom cycle and the preimage of the current boundary.
    odd = t.Series(t.matrix(9, (5, 2, 1), (7, 0, 2), (0, 6, 1), (2, 8, 1)))
    tree = total.constant()
    mix = tree * odd + odd * tree
    assert mix * tree == tree * mix
    assert not any((mix * mix * mix).nonzero())
    # Transport an honest contraction across a constant chain automorphism
    # followed by its quantum commutator completion.
    mix = (d + q) * odd + odd * (d + q)
    V = t.unit(9) + mix
    W = t.unit(9) + mix.constant() * mix.constant() - mix.constant()
    W = (W * V).inv() * W
    assert V * W == W * V == t.unit(9)
    c = transport * V * j
    e = r * W * back
    hom = transport * V * (h + t.Series(t.matrix(9, (3, 4, 1)))) * W * back
    t.check(total, c, e, hom, s)
    F = e * a
    G = b * c
    K = b * hom * a
    L = e * k * c
    assert F * Q == s * F and G * s == Q * G
    assert t.unit(5) - G * F == Q * K + K * Q
    assert t.unit(3) - F * G == s * L + L * s
    strict = G * (F * G).inv()
    R = t.unit(5) - strict * F
    norm = R * K * R
    assert G - strict == -(Q * strict * L + strict * L * s)
    t.check(Q, strict, F, norm * Q * norm, s)

    assert a[1] == -k[0] * total[1] * a[0]
    assert b[1] == -b[0] * total[1] * k[0]
    assert k[1] == -k[0] * total[1] * k[0]
    assert Q[1] == b[0] * total[1] * a[0]
    assert G[1] == b[1] * c[0] + b[0] * c[1]
    assert F[1] == e[1] * a[0] + e[0] * a[1]
    assert K[1] == b[1] * hom[0] * a[0] + b[0] * hom[1] * a[0] + b[0] * hom[0] * a[1]
    assert L[1] == e[1] * k[0] * c[0] + e[0] * k[1] * c[0] + e[0] * k[0] * c[1]
    assert (
        -G[1] * F[0] - G[0] * F[1]
        == Q[1] * K[0] + Q[0] * K[1] + K[1] * Q[0] + K[0] * Q[1]
    )
    assert (
        -F[1] * G[0] - F[0] * G[1]
        == s[1] * L[0] + s[0] * L[1] + L[1] * s[0] + L[0] * s[1]
    )
    diff = t.unit(3) - F * G
    print("loop supports on the charged block with formal source mixing")
    for name, row in zip(
        ("F", "G", "K_phys", "K_H", "1-FG", "G-strict"), (F, G, K, L, diff, G - strict)
    ):
        print(name, row.nonzero())
    assert any(diff.nonzero())
    print(
        "all four first variations and both retract identities through loop order", t.N
    )


if __name__ == "__main__":
    test()
