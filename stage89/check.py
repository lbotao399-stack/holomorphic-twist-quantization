"""Replay the cut analysis and two independent evaluations of the periods."""

import sympy as s
from table import compare, arbitrary
import ward
import simplex89 as solver
from matrices import mu  # noqa: E402
from radial import Edge, Word, q, finite  # noqa: E402


def words(entries, jet, p, k):
    # Independent Cartesian UV Taylor series. External minus momenta are zero.
    def shift(a, b):
        return -a / 2, s.I * b / 2, -b / 2, s.I * a / 2

    replace = dict(zip(solver.p + solver.k, p + k))
    x, y, z, w = q
    replace.update(zip(mu, (x + s.I * w, s.I * y + z, s.I * y - z, x - s.I * w)))
    for tags, value in entries.items():
        v = s.sympify(value * jet).xreplace(replace)
        shifts = solver.shifts if len(tags) == 3 else solver.shifts[:2]
        rr = [shift(*(x.xreplace(replace) for x in xy)) for xy in shifts]
        # All three positions, including the scalar power of the short line.
        if "R" in tags:
            yield Word(
                v,
                1,
                tuple(Edge(delta, int(tag != "R")) for tag, delta in zip(tags, rr)),
            )
        else:
            for rate in [0, 1]:
                for ep in [0, 1]:
                    E = []
                    for tag, delta in zip(tags, rr):
                        if tag == "K":
                            E.append(Edge(delta, 0, rate))
                        elif tag == "B":
                            E.append(Edge(delta, 2 - ep))
                        else:
                            E.append(Edge(delta, 1))
                    yield Word(v * (2 * rate - 1), ep, tuple(E))


def integrals(rows):
    count = 0
    a, b = solver.q
    log = solver.log
    rep = {
        "Z": ("gg", "Z"),
        "DY": ("fg", "DY"),
        "bY": ("bg", "fY"),
        "cY": ("gg", "cY"),
        "V0": ("0g", "fY"),
        "V1": ("1g", "fY"),
    }
    assert s.expand(solver.cut("DY") + s.Rational(1, 2) + log) == 0
    assert solver.cut("cY") == 0
    for x, y in zip(solver.q, solver.p):
        assert s.expand(solver.cut("cY", x) - s.I * s.sqrt(2) * y * (1 + log) / 4) == 0
    assert solver.cut("V0", b) == s.Rational(1, 3)
    assert solver.cut("V1", a) == -s.Rational(1, 3)
    assert solver.cut("V1", b) == solver.cut("V0", a) == 0
    for name, (ends, w) in rep.items():
        group = {key[2]: v for key, v in rows.items() if key[:2] == (ends, w)}
        for pp, kk in [((1, 0), (0, -1)), ((1, 2), (-1, 1))]:
            p = tuple(map(s.Integer, pp))
            k = tuple(map(s.Integer, kk))
            test = [1, a, b, a * b, a**2, b**2]
            if pp[1] == 0:
                test.extend([a**3, a**2 * b, a * b**2, b**3])
            for jet in test:
                got = finite(words(group, jet, p, k))
                expected = solver.cut(name, jet).xreplace(
                    dict(zip(solver.p + solver.k, p + k))
                )
                assert not s.expand(got - expected), (name, pp, kk, jet, got, expected)
                count += 1
        print(name, "independent Cartesian integrals verified")
    print(count, "radial tests versus the shifted simplex")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    rows = compare()
    arbitrary()
    integrals(rows)

    ward.run()
    ward.ordered()
