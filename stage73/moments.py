"""Ordinary plus jets on any slot of an off-shell two-letter Ward insertion."""

from collections import defaultdict
from functools import cache
from itertools import product
from math import factorial
import json
import sympy as sp

from integrand import data, H, T, ROOT, POL

k = sp.symbols("k0 k1")
p = tuple(leg["p"][:2] for leg in H.L.LEGS)


@cache
def momentum(vector, component):
    return sum(c * q[component] for c, q in zip(vector, p))


@cache
def homogeneous(nodes, r, s):
    """Coefficient of t^r u^s in the product of inverse linear forms."""
    if r == s == 0:
        return sp.S.One
    if not nodes or min(r, s) < 0:
        return sp.S.Zero
    z = nodes[-1]
    return sp.expand(
        homogeneous(nodes[:-1], r, s)
        + momentum(z, 0) * homogeneous(nodes, r - 1, s)
        + momentum(z, 1) * homogeneous(nodes, r, s - 1)
    )


@cache
def moment(nodes, r, s):
    """Unnormalized simplex integral of (-K0)^r (-K1)^s."""
    return (
        (-1) ** (r + s)
        * factorial(r)
        * factorial(s)
        * homogeneous(nodes, r, s)
        / factorial(len(nodes) + r + s - 1)
    )


@cache
def average(u, v, r, s, lines, factors):
    nodes = tuple(sorted(tuple(sk * j for j in shift) for sk, shift in lines))
    z = k[0] ** u * k[1] ** v
    for component, sign, shift in factors:
        z *= sp.I * (sign * k[component] + momentum(shift, component))
    z = sp.diff(z, k[0], s, k[1], r) * (-1) ** s
    return sp.expand(
        sum(a * moment(nodes, i, j) for (i, j), a in sp.Poly(z, *k).terms())
    )


@cache
def outside(w, n):
    z = sp.I ** (w & 1)
    for j in range(n):
        for h, rank in enumerate(T.MOM[j] if j < len(T.MOM) else ()):
            z *= p[j][h] ** (w // rank % 16)
        slot = w // POL[j] % 16
        assert slot in ((3, 4) if j == 0 else (1, 2))
        z *= H.L.LEGS[j]["V" if j else "L"][slot - 1]
    return z


@cache
def distributions(slots, jets, split):
    """Return momenta and the graph name suffix at each Leibniz assignment."""
    per_letter = []
    for index, dirs in enumerate(jets, 1):
        parts = [(sk, v) for name, sk, v in slots if name == str(index)]
        assert parts
        if split:
            per_letter.append(
                [
                    (
                        "".join(f"d{b}s{i}" for b, i in zip(dirs, where, strict=True)),
                        tuple((b, *parts[i]) for b, i in zip(dirs, where, strict=True)),
                    )
                    for where in product(range(len(parts)), repeat=len(dirs))
                ]
            )
        else:
            net = sum(sk for sk, v in parts)
            shift = tuple(map(sum, zip(*(v for sk, v in parts), strict=True)))
            per_letter.append([("", tuple((b, net, shift) for b in dirs))])
    return tuple(
        ((s1, s2), tuple(sorted(x + y))) for (s1, x), (s2, y) in product(*per_letter)
    )


@cache
def tag(label, suffixes):
    part, sequence, names, placement = label
    letters = "*".join(
        x + y for x, y in zip(names[0].split("*"), suffixes, strict=True)
    )
    return part, " :: ".join(
        (sequence, ",".join([letters, *names[1:]]), str(placement))
    )


def integrate(table, jets=((), ()), *, split=False):
    result = defaultdict(int)
    for (label, ck, sig, r, h, w), c in table.items():
        n, lines, slots = sig
        degree = len(lines[0][1])
        digits = T.decode(w)[1:5]
        assert n - 2 == sum(digits[2:]) + r // 2
        for suffixes, factors in distributions(slots, jets, split):
            z = average(*digits, lines, factors)
            if z:
                key = (*tag(label, suffixes), ck, h)
                result[key] += sp.Rational(c) * outside(w, degree) * z
    out = {"E": {}, "D0": {}}
    for (part, name, ck, h), z in result.items():
        z = sp.expand(z)
        assert not z.has(sp.Float)
        if not z:
            continue
        slot = (
            out[part]
            .setdefault(name, {})
            .setdefault(H.L.ck_json(ck), {"fin": "0", "pole": "0"})
        )
        slot["fin" if h else "pole"] = str(z)
    return out


def compare(new, reference):
    assert set(new) == set(reference)
    count = 0
    for key, rows in reference.items():
        assert set(new[key]) == set(rows), (
            key,
            len(new[key]),
            len(rows),
            next(iter(set(new[key]) ^ set(rows))),
        )
        for graph, colours in rows.items():
            other = new[key][graph]
            assert set(colours) == set(other)
            for ck, entry in colours.items():
                count += 1
                if entry != other[ck]:
                    for part in ("fin", "pole"):
                        assert (
                            sp.expand(
                                sp.sympify(entry[part]) - sp.sympify(other[ck][part])
                            )
                            == 0
                        ), (key, graph, ck, entry, other[ck])
    return count


def test(order):
    table = data("ff", 0, order, constant=order == 4)
    assert not data("ff", 0, order, True)
    names = {
        2: ["0_-", "-_0", "1_-", "-_1"],
        3: ["-_-", "0_-", "-_0", "1_-", "-_1"],
        4: ["-_-"],
    }
    for name in names[order]:
        jets = tuple(tuple(int(i) for i in z if i != "-") for z in name.split("_"))
        if order == 4:
            d = json.loads((H.S36 / "out/ff4_offshell.json").read_bytes())
            old = {"E": d["g4_LVVV"], "D0": d["g4_LVVV_D0"]}
        else:
            old = json.loads((H.OUT / f"g{order}_{name}.json").read_bytes())
        saved = integrate(table, jets, split=True)
        print("ff", order, name, compare(saved, old), "graph-colour rows", flush=True)
    return table


def vf():
    for b in (0, 1):
        d = json.loads((ROOT / "stage72" / f"vf{b}.json").read_bytes())
        for order, fields, ghost in (
            (1, "L", False),
            (1, "c", True),
            (2, "LV", False),
            (2, "cV", True),
        ):
            table = data("Vf", b, order, ghost)
            print(
                "Vf",
                b,
                fields,
                compare(integrate(table), d[fields]),
                "graph-colour rows",
                flush=True,
            )


if __name__ == "__main__":
    vf()
    for order in (2, 3, 4):
        test(order)
