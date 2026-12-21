"""Check the marked chain, heat moments, ordered jets and curvature signs."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product

import sympy as s
import chains
import matrices
from jets import beta, counts, moment, ordered, symmetric
from matter import commands, finite, first, p, plus, q, zero  # noqa: E402


def radial():
    moments = 0
    # Independently perform the angular and radial integrals in Cartesian
    # coordinates, including zero-time K and both ends of the interval.
    lines = ((1, zero), (-1, first(-p)))
    marks = {"RP": (0, 0), "PR": (1, 1), "KB": (0, 1), "BK": (1, 0)}
    for field, name in [
        ("c", "c"),
        ("b", "b"),
        ("g", "gamma"),
        ("f", "psi"),
        ("01", "curvature"),
    ]:
        entries = {}
        for (pair, output, tag), v in chains.bubbles().items():
            if pair != ("01" if field == "01" else field + "0"):
                continue
            v = v.subs({matrices.mu[0]: plus(q), chains.external(0)[0]: p})
            entries[marks[tag]] = s.integrate(v, (matrices.t, 0, 1))
        for n in range(5):
            for k in range(1 if field != "01" else 5 - n):
                val = finite(
                    commands(lines, entries, plus(q) ** n * (p - plus(q)) ** k)
                )
                expected = (
                    2 * s.I * beta(n, k) * p ** (n + k)
                    if field == "01"
                    else 2 * moment(name, n) * p ** (n + 1)
                )
                assert s.expand(val - expected) == 0, (field, n, k, val, expected)
                moments += 1
    print(
        moments,
        "independent angular and radial moments, both K orientations and both short boundaries",
    )


def invariant(row):
    # Two sites paired by an invariant evaluation. Remove the common
    # -rho^2 from a move. For a curvature insertion remove C_ad rho_1/2
    # on the SECOND slot (Python slot 1). A move on one slot has
    # negative sign, a mixed curvature gives -rho_A rho_B on slot 1.
    if row.kind == "move":
        return -1 if row.i == row.j else 1
    if row.kind == "curvature":
        return 1 if row.i == row.j == 1 else -1
    return 1


def sum_rows(rows):
    out = defaultdict(F)
    for c, r in rows:
        key = (r.kind, r.word, r.i if r.kind == "self" else None)
        out[key] += c * invariant(r) * r.coefficient
    return {k: v for k, v in out.items() if v}


def jets():
    tests = 0
    for left, right in [("gamma", "psi"), ("b", "dc1"), ("dc0", "dc1"), ("b", "b")]:
        for a, b, c, d in product(range(5), repeat=4):
            if a + b + c + d > 5:
                continue
            sym = ((left, (a, b)), (right, (c, d)))
            firsts = set(permutations((0,) * a + (1,) * b))
            seconds = set(permutations((0,) * c + (1,) * d))
            weight = F(1, len(firsts) * len(seconds))
            rows = (
                (weight, z)
                for i in firsts
                for j in seconds
                for z in ordered(((left, i), (right, j)))
            )
            assert sum_rows(rows) == sum_rows((1, z) for z in symmetric(sym)), sym
            tests += 1
    print(
        tests,
        "ordered averages agree with symmetric invariant jets, including both dotted directions",
    )


def commutator():
    # [D_0,D_1]X, with the same external generators at each end.
    # The nonlinear commutator gives 2 before Lie reduction. The linear
    # curl can still pair with a connection on any remaining jet.
    n = 0
    for field in ("gamma", "psi", "b", "dc0", "dc1"):
        for a in range(4):
            for b in range(4):
                seq = (0,) * a + (1,) * b
                result = defaultdict(F)
                for sign, comm in [(1, (0, 1)), (-1, (1, 0))]:
                    w = ((field, comm + seq), ("b", (1, 0)))
                    for row in ordered(w):
                        result[row[:-1]] += sign * row.coefficient
                nonzero = {k: v for k, v in result.items() if v}
                expected = (
                    "curvature",
                    0,
                    0,
                    ((field, counts(seq)), ("b", (1, 1)), ("b", (0, 0))),
                )
                rhs = defaultdict(F, {expected: 2})
                # Direct F_01 insertion. Choose the generator inside F_01
                # and one connection on any remaining ordered derivative.
                # Sum u*(1-u)^m over all prefix derivatives that hit it.
                original = ((field, seq), ("b", (1, 0)))
                for j, (label, dots) in enumerate(original):
                    for k, dot in enumerate(dots):
                        for bits in product((0, 1), repeat=k):
                            attached = tuple(dots[i] for i, z in enumerate(bits) if z)
                            rest = (
                                tuple(dots[i] for i, z in enumerate(bits) if not z)
                                + dots[k + 1 :]
                            )
                            out = [(tag, counts(ds)) for tag, ds in original]
                            out[j] = label, counts(rest)
                            out.append(("b", counts((dot,) + attached)))
                            m = len(attached)
                            rhs["curvature", 0, j, tuple(out)] -= F(
                                1, (m + 1) * (m + 2)
                            )
                assert nonzero == {k: v for k, v in rhs.items() if v}, (
                    field,
                    a,
                    b,
                    nonzero,
                    rhs,
                )
                n += 1
    print(n, "ordered commutators reproduce the quadratic and linear curvature cuts")


def colour():
    # Test a free invariant metric with a non-orthogonal frame and a centre.
    # The scalar factors come from an arbitrary-frame Levi-Civita tensor on
    # three coordinates. A fourth central coordinate has no structure tensor.
    B = s.Matrix([[1, 1, 0, 1], [0, 2, 1, 0], [0, 1, 1, 1], [0, 0, 0, 1]])
    metric = B.T * B
    upper = metric.inv()
    f = [s.zeros(4) for _ in range(4)]
    for k, i, j in product(range(4), repeat=3):
        f[k][i, j] = s.det(B[:3, [i, j, k]])
    ad = [upper * v for v in f]
    # ad[k]^i_j = kappa^{i l} f_{l k j} = -kappa^{i l} f_{l j k}.
    ad = [-A for A in ad]
    assert all(A.T * metric + metric * A == s.zeros(4) for A in ad)
    cas = -sum(
        (upper[i, j] * ad[i] * ad[j] for i, j in product(range(4), repeat=2)),
        s.zeros(4),
    )
    assert cas.rank() == 3
    for c in range(4):
        pair = upper * f[c] * upper
        for j in range(4):
            assert pair[:, j] == sum(
                (upper[j, k] * ad[k][:, c] for k in range(4)), s.zeros(4, 1)
            )
        double = sum(
            (pair[i, j] * ad[i] * ad[j] for i, j in product(range(4), repeat=2)),
            s.zeros(4),
        )
        assert 2 * double == sum((cas[i, c] * ad[i] for i in range(4)), s.zeros(4))
        contraction = s.Matrix(
            [
                sum(f[k][i, j] * pair[i, j] for i, j in product(range(4), repeat=2))
                for k in range(4)
            ]
        )
        assert upper * contraction == cas[:, c]
    print(
        "invariant metric with off-diagonal entries and centre, both generator orders agree"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    matrices.consistency()
    chains.check()
    radial()
    colour()
    commutator()
    jets()
