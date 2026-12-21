"""Regenerate the all-word coefficients from their exact symbols or the vertices."""

from pathlib import Path
import argparse
import subprocess
import sys
import tempfile

import catalog
import lower
import points
import transport
from channel import HERE, P, QQ, canonical, gaussian, cone
from moments import A, B, scales, evaluate
from rectangle import K, box, log
from reduce import coefficients, predict, signed


def graphs():
    with tempfile.TemporaryDirectory() as temp:
        subprocess.run(
            [sys.executable, "-B", "all_words.py", "0,1,2,3,4,5,6", "1,2", temp],
            stdout=subprocess.DEVNULL,
            cwd=HERE,
            check=True,
        )
        catalog.check(Path(temp))
        log = subprocess.check_output(
            [sys.executable, "-B", "independent.py"], text=True, cwd=HERE
        )
        assert log == (HERE / "independent.jsonl").read_text()
    print("sparse and dense graphs reproduced", flush=True)


def factors(h, c, m, g):
    rho, u, z, w = cone.rho, cone.u, cone.z, cone.w
    d = cone.R.one
    if c == 0:
        d *= z
    if h == 0:
        if c == 2:
            d *= w
        if m in A[h] and c not in A[h]:
            d *= rho
        if m in B[h] and c not in B[h]:
            d *= 1 - rho
        if m == 1:
            d *= u
        if (c, m) == (3, 0):
            assert not g.subs(rho, 0).subs(z, 1)
        if (c, m) == (4, 2):
            assert not g.subs(rho, 1).subs(w, 1)
    elif h == 1:
        assert c in (0, 1, 3, 4) and m != 1
        if c == 3 and m is not None:
            d *= w - z
        if m != 2 or c == 1:
            d *= rho
        if m == 2:
            d *= 1 - rho
        if c == 1 and m == 2:
            d *= 1 - u
    else:
        assert h == 3 and c in (0, 1, 3) and m != 1
        if c == 3:
            d *= 1 - z
        if c == 1 or m == 2:
            d *= (1 - rho) * (1 - u)
    assert not g % d, (h, c, m, d, g)


def reverse(g, h, c, m):
    out = K.zero
    for X, Y, d in scales(g, h, c, m):
        for (a, b, e, p, n, j), v in d.items():
            out += v * box(b + j, a + n, e, p, Y, X)
    return out


def test(raw):
    seen = set()
    jets = (P.one, *P.gens, P.gens[0] * P.gens[3])
    for name, i, c, m, f in transport.lines(raw):
        h, c, m, f = canonical(i, c, m, f)
        key = h, c, m, tuple(sorted(f.items()))
        if key in seen:
            continue
        seen.add(key)
        for jet in jets:
            g = gaussian(f, h, jet)
            factors(h, c, m, g)
            res, low, bare, dressed = evaluate(g, h, c, m)
            assert reverse(g, h, c, m) == bare, (key, jet, bare)
            for side in (0, 1):
                assert lower.direct(h, c, m, f, jet, side) == (res[side], low[side]), (
                    key,
                    jet,
                    side,
                )
            assert predict(g, h, c, m) == coefficients(dressed)[5:]
    assert len(seen) == 717
    print("distinct marked polynomials with positions", len(seen))
    print("opposite integration orders and period predictions", len(seen) * len(jets))
    print("direct lower loop comparisons", len(seen) * len(jets) * 2, flush=True)


def integrated(raw):
    values = transport.evaluate(raw)
    assert transport.archive(values) == transport.RESULT.read_text()
    key = ("b c g", "c g", (3, 0, 0, 0, 0, 1))
    assert values[key][3] == 2 * log(QQ(6, 5))
    for flag, want in [(False, (135, 67)), (True, (120, 57))]:
        terms = transport.project(values, flag)
        counts = (len(terms), sum(signed(v) > 0 for v in terms.values()))
        assert counts == want
        print(
            "after path integral" if flag else "before path integral",
            len(terms),
            "nonzero prefactors,",
            counts[1],
            "positive real coefficients after stripping the prefactors",
        )
    for key in [("b b b", "b b"), ("b c g", "c g"), ("g g g", "c c")]:
        for (w, o, p), v in transport.project(values, False).items():
            if (w, o) == key:
                print(w, "->", o, transport.factor(p), *coefficients(v))
    for jet in (P.one, *P.gens, P.gens[1] * P.gens[2], P.gens[1] ** 2 * P.gens[3] ** 3):
        import period

        expected = period.total(jet)
        key = ("b b b", "b b", (3, 0, 0, 0, 0, 1))
        v = transport.evaluate(raw, jet, key[:2])[key][0]
        a, b, c, _, _, d, *_ = coefficients(v)
        assert expected == a + b * period.L2 + c * period.L3 + d * (
            period.D2 - period.D3
        )
    print("Stage 74 two-sector integral reproduced for seven inputs")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--graphs", action="store_true")
    args = p.parse_args()
    if args.graphs:
        graphs()
    points.check()
    raw = catalog.decode(catalog.dataset()["marked"])
    integrated(raw)
    test(raw)
