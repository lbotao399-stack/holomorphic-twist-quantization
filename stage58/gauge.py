"""BRST variation of the finite graph, including all simplex faces."""

from collections import Counter, defaultdict
import sympy as sp
from wilson import V, A, lb, p, times, rows, simple, I as actions, tensor_rows
from chain import d, dot, I, get, difference

labels = "CDEF"
axis = dict(zip(labels, times))
momenta = dict(zip(labels, p))


def linear(n):
    """The derivative slot has name D and the ghost follows the odd gaugino."""
    ans = {}
    sub = {x: y for before, after in zip(A, (p[1], *A)) for x, y in zip(before, after)}
    for (fs, s, reg, w), v in difference(get("unmarked", n)).items():
        ans[reg, w] = sp.expand(-I * v.xreplace(sub))
    return ans


def nonlinear(n):
    """sR - R(sO), in boundary coordinates of the n-slot ordered simplex."""
    if n == 2:
        return {}
    result = defaultdict(int)
    old = labels[: n - 1]
    new = labels[:n].replace("D", "")
    rename = str.maketrans(old + old.lower(), new + new.lower())
    for (fs, s, reg, w), v in difference(get("unmarked", n - 1)).items():
        reg = reg.translate(rename)
        w = w.translate(rename)
        # Gauge rotations on psi at beta and on phibar at alpha.
        result[reg, "0", "D" + w] -= v
        result[reg, "1", w + "D"] += v
        for i, k in enumerate(w):
            # Adjoint action in slot k after putting L before c.
            for term, sign in [("D" + k, 1), (k + "D", -1)]:
                if k.islower():
                    term = term[::-1].lower()
                result[reg, k.upper(), w[:i] + term + w[i + 1 :]] += sign * v
    return simple(result)


def faces(reg, w, f, out):
    # Write f exp(E) as a divergence plus a constant. The independent
    # plus momenta determine the fluxes. Exact division is checked below.
    rest = sp.expand(f)
    div = 0
    for j, c in enumerate(reg):
        x = axis[c]
        p0 = momenta[c][0]
        flux = sp.cancel(f.coeff(p0) / (I * d[0]))
        if not flux:
            continue
        assert flux.is_polynomial()
        assert not flux.has(*[q for pair in p for q in pair])
        rest -= I * dot(d, momenta[c]) * flux
        div += sp.diff(flux, x)
        # Upper face t_j=t_(j-1), lower t_j=t_(j+1).
        for idx, sgn in ((j - 1, 1), (j + 1, -1)):
            neighbor = "1" if idx < 0 else "0" if idx == len(reg) else reg[idx]
            if c == "D" or neighbor == "D":
                mark = neighbor if c == "D" else c
                val = axis[mark] if mark in axis else int(mark)
                out[reg.replace("D", ""), mark, w] += sgn * flux.subs(axis["D"], val)
            elif neighbor in ("0", "1"):
                out[reg, c + "=" + neighbor, w] += sgn * flux.subs(x, int(neighbor))
            else:
                # Canonical representative for a face shared between orderings.
                a, b = sorted((c, neighbor))
                out[reg.replace(b, ""), a + "=" + b, w] += sgn * flux.subs(
                    axis[b], axis[a]
                )
    assert sp.expand(rest - div) == 0, (reg, w, sp.expand(rest - div))


def check(n, data):
    raw = {
        (reg, w): v
        for (fs, source, reg, w), v in data.items()
        if not source and fs[:2] == "Lc"
    }
    swapped = {
        (reg, w): v
        for (fs, source, reg, w), v in data.items()
        if not source and fs[:2] == "cL"
    }
    rename = str.maketrans("CDcd", "DCdc")
    exchange = {
        a: b
        for i, j in ((0, 1), (1, 0))
        for a, b in zip((*lb[i], *p[i], times[i]), (*lb[j], *p[j], times[j]))
    }
    assert swapped == simple(
        {
            (r.translate(rename), w.translate(rename)): -v.xreplace(exchange)
            for (r, w), v in raw.items()
        }
    )
    assert not any(fs[:2] == "cc" for fs, *_ in data)
    deriv = linear(n)
    residual = simple(
        {k: raw.get(k, 0) - deriv.get(k, 0) for k in raw.keys() | deriv.keys()}
    )
    edges = defaultdict(int)
    for (r, w), f in residual.items():
        faces(r, w, f, edges)
    result = simple(edges)
    expected = nonlinear(n)
    assert result == expected, (
        n,
        next(
            (
                (k, result.get(k), expected.get(k))
                for k in result.keys() | expected.keys()
                if result.get(k) != expected.get(k)
            ),
            None,
        ),
    )
    assert bool(result) == (n > 2)
    print(
        "degree",
        n,
        "Lc rows",
        len(raw),
        "linear",
        len(deriv),
        "divergences",
        len(residual),
        "surviving faces",
        len(expected),
        "mismatches",
        0,
        flush=True,
    )


def fourth(n, stats):
    assert n == 4
    root = V.source("phib:P", "Psi:P")["O"]
    v = actions.blocks()
    for i in range(3):
        for j in range(3 - i):
            seq = (
                [v["sg_P"]] * i
                + [v["Y2_P"]]
                + [v["Pg_P"]] * j
                + [v["DeltaB"]]
                + [v["Pg_P"]] * (2 - i - j)
            )
            for ordered in (seq, seq[::-1]):
                for fields in (("L", "c", "V", "V"), ("c", "L", "V", "V")):
                    stats["sequences"] += 1
                    for (src, ck, sig, h), value in tensor_rows(
                        root, fields, ordered, stats
                    ).items():
                        assert "D[" not in src
                        yield (
                            fields,
                            tuple(t.name for t in ordered),
                            src,
                            ck,
                            sig,
                            h,
                            value,
                        )


if __name__ == "__main__":
    for n in (2, 3):
        check(n, get("marked", n))
    stats = Counter()
    check(4, rows(4, stats, method=fourth))
    print("four-field restricted skeletons", dict(sorted(stats.items())))
