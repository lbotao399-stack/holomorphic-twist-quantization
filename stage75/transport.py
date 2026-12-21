"""Exact marked graph contribution. Supply the three ordered input letters,
the two ordered output letters and optionally the three derivative strings.
'0' and '1' select coordinates in the ordered output frame. Use '-' for none.
"""

from collections import defaultdict
import json
import argparse

import sympy as sp
from catalog import dataset, decode, HERE
from rectangle import K, expr
from reduce import coefficients
from channel import P, cone
from moments import integrate

RESULT = HERE / "zero.json"


def lines(raw):
    for key, v in raw.items():
        for choice, f in v.items():
            graph, edge = choice.split(":")
            c, m = cone.line_numbers(edge)
            yield key, int(graph), c, m, f


def evaluate(raw, jet=P.one, only=None):
    result = defaultdict(lambda: defaultdict(lambda: K.zero))
    for key, idx, c, m, f in lines(raw):
        if only is not None and key[:2] != only:
            continue
        value = integrate(idx, c, m, f, jet)[-1]
        result[key][idx] += value
    return result


def project(result, integrated):
    terms = defaultdict(lambda: K.zero)
    for (w, o, (g, y, ybar, t, rt, im)), parts in result.items():
        v = sum(parts.values(), K.zero)
        if integrated:
            v = -v / ((t + 1) * (t + 2))
            t = 0
        terms[w, o, (g, y, ybar, t, rt, im)] += v
    return {k: v for k, v in sorted(terms.items()) if v}


def archive(values):
    rows = []
    for (w, o, pref), d in sorted(values.items()):
        value = sum(d.values(), K.zero)
        rows.append(
            [
                w,
                o,
                list(pref),
                str(value),
                {str(k): str(v) for k, v in sorted(d.items())},
            ]
        )
    return json.dumps(rows, indent=1) + "\n"


def factor(pref, integrated=False):
    g, y, yb, t = sp.symbols("g y ybar t")
    return sp.prod(v**i for v, i in zip([g, y, yb, t, sp.sqrt(2), sp.I], pref)) * (
        1 if integrated else t - 1
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", nargs="?", default="b,c,g")
    p.add_argument("output", nargs="?", default="c,g")
    p.add_argument("dots", nargs="*")
    p.add_argument("--integrated", action="store_true")
    p.add_argument("--exact", action="store_true")
    p.add_argument(
        "--write",
        action="store_true",
        help="Regenerate all entries for undifferentiated inputs",
    )
    a = p.parse_args()
    raw = decode(dataset()["marked"])
    if a.write:
        RESULT.write_text(archive(evaluate(raw)))
        return
    w, o = a.input.replace(",", " "), a.output.replace(",", " ")
    for s, n in ((w, 3), (o, 2)):
        if len(s.split()) != n or set(s.split()) - set("b c g be".split()):
            p.error(s)
    dots = [s.replace("-", "") for s in a.dots]
    if len(dots) > 3 or set("".join(dots)) - set("01"):
        p.error("use 0 or 1 for each jet coordinate")
    jet = cone.jet(dots)
    values = evaluate(raw, jet, (w, o))
    print("first interval, ordered trace", w, "->", o, "momentum multiplier", jet)
    print(
        "common factor det(p1,p2) / (16*pi**2)**2 and Fourier i**"
        + str(sum(map(len, dots)))
    )

    def display(v):
        return expr(v) if a.exact else "[" + ", ".join(map(str, coefficients(v))) + "]"

    for k, v in sorted(values.items()):
        for i, part in sorted(v.items()):
            print("diagram", i, factor(k[2]), "*", display(part))
    terms = project(values, a.integrated)
    if not terms:
        print("total", 0)
    for (_, _, pref), v in terms.items():
        print("total", factor(pref, a.integrated), "*", display(v))


if __name__ == "__main__":
    main()
