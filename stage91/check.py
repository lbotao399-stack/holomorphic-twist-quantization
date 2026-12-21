from collections import Counter
import sympy as s

from contacts import gaussian, region, response, jet
from graded import kernel, mu, external, rows
from matrices import raw_inputs, tables, expand, chg, projection, r, labels as fields
from opened import rows as ordinary, response as ordinary_response
from simplex89 import cut
from table import expected


def connection():
    d = tables()["vector"][0][0]
    k = tables()["vector"][0][3]
    A = expand(-d["h"].T * k)
    assert [fields[i] for i in rows] == [
        "bar_lambda_dot+",
        "bar_lambda_dot-",
        "psi_+",
        "lambda_-^ddagger",
    ]
    for i in range(2):
        e = raw_inputs()[4 + i, :24]
        b = s.eye(24)[6 + i, :]
        c = s.eye(24)[9, :]
        assert expand((e * d["M"].T).xreplace(chg)) == mu[i] * c - 2 * b
        assert expand(b * d["h"].T) == -e / 2
        assert expand(b * A) == e * k / 2
        for op in ("h", "GH", "Pi"):
            assert not expand(e * d[op].T).todok()
        assert projection()[0, 6 + i] == r[i] / 2
    print(
        "both plus components: M V, h gaugino, BV contact, vanishing split ends verified"
    )


def compare():
    for leg in (0, 1):
        for form in (True, False):
            data = kernel(leg, form)
            lengths = Counter()
            for (pair, w), values in data.items():
                lengths[len(w)] += len(values)
            print(
                "interval",
                leg,
                "form",
                int(form),
                len(data),
                "ordered channels",
                sorted(lengths.items()),
            )
            if not form:
                simple = {
                    (p, w): {t.index("K"): v for t, v in row.items()}
                    for (p, w), row in data.items()
                    if set(p) <= set("cbgf01")
                }
                assert simple == ordinary(bool(leg))
            elif leg:
                assert not data
            else:
                for (p, w, tag), v in expected().items():
                    assert not s.expand(data[p, w][tag] - v), (
                        p,
                        w,
                        tag,
                        data[p, w][tag],
                        v,
                    )
    x, y, l, m = mu
    assert gaussian(l * m * x * y, 2) == -1
    assert gaussian(m**2 * x**3, 2) == 6 * x
    for n in range(1, 7):
        assert region((0,) * n) == s.Rational(1, s.factorial(n + 1))
    for i in range(2):
        p = external(0)[i]
        for h in range(6):
            for j in range(3):
                J = mu[i] ** h * (p - mu[i]) ** j
                assert (
                    s.expand(
                        response(str(i) + "c", "c", J)
                        + 2
                        * p ** (h + j + 1)
                        * s.factorial(h)
                        * s.factorial(j)
                        / s.factorial(h + j + 1)
                    )
                    == 0
                )
    print(
        "36 connection-ghost moments, six simplex volumes, mixed and repeated Wick derivatives verified"
    )
    for J in (1, x, y, x * y, x**2 * y):
        for a, w, name in [
            ("gg", "Z", "Z"),
            ("fg", "DY", "DY"),
            ("bg", "fY", "bY"),
            ("gg", "cY", "cY"),
            ("0g", "fY", "V0"),
            ("1g", "fY", "V1"),
        ]:
            assert not s.expand(response(a, w, J) - cut(name, J))
        for pair, w in [("fg", "cc"), ("0f", "cf"), ("bg", "cg")]:
            assert not s.expand(
                response(pair, w, J, form=False) - ordinary_response(pair, w, J)
            )
    print("30 potential and 15 ordinary cut integrals agree with Stages 89 and 90")
    for i in range(2):
        for j in range(2):
            a = str(i) + "uv"[j]
            val = response(a, "c")
            assert s.expand(val + external(0)[i] * external(0)[j] / 2) == 0, val
    print("four connection-gaugino bubbles verified")
    print("one ordered gaugino pair at zero input derivatives", list(jet("uv")))


if __name__ == "__main__":
    connection()
    compare()
