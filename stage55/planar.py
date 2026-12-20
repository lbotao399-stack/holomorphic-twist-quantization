"""Recover the adjoint tables, retaining the formal rank throughout."""

from collections import defaultdict
from pathlib import Path
import json
import sys
import sympy as sp
from matrix_traces import matrix
from majorana import V
from endpoints import corner, X, Y

ROOT = V.ROOT
B = sp.symbols("B1 B2")
C = sp.symbols("C1 C2")
y2, y3 = sp.symbols("y2 y3")
g = sp.Symbol("g")
al, be = V.DP.al, V.DP.be
SUB = {V.NC.YC: 1 - y2 - y3, V.NC.YW: y3}


def select(name, record):
    if name == "f f":
        return not any(t.startswith("P") for t in record["output"])
    if name == "f f (matter outputs)":
        return all(t.startswith("P") for t in record["output"])
    return True


def density(name, records):
    """Site order fixed. Both labelled external orderings were enumerated."""
    out = defaultdict(int)
    for r in records:
        if not select(name, r):
            continue
        f = tuple(map(tuple, r["network"]))
        net = f, tuple(map(tuple, r["deltas"]))
        power = sum(item[0] in ("F", "r") for item in f)
        assert len(f) == 2 and not r["deltas"] and all(item[0] != "Y" for item in f)
        components = {"HK": sp.sympify(r["HK"])}
        for src, v in r["Majorana"].items():
            part = src.split()[0]
            tag = {"E": "E", "DS": "Delta0" if "lb" in name else "Delta"}[part]
            components[tag] = components.get(tag, 0) + sp.sympify(v)
        for rev in (False, True):
            mom = (C, B) if rev else (B, C)
            swap = dict(zip((*V.AN.bp, *V.AN.cp), (*mom[0], *mom[1]), strict=True))
            cell = r["cell"] if not rev else r["cell"][0] + str(3 - int(r["cell"][1]))
            odd = all(letter.startswith(("cc", "PS")) for letter in r["output"])
            sign = -1 if rev and odd else 1
            mult = 2 if "lb" in name else 1
            w = sp.Rational(mult * sign, 2) * g**power
            for token in r["output"]:
                pos = int(token[-1])
                if rev:
                    pos = 1 - pos
                w *= sp.Symbol(token[:-1] + str(1 + pos))
            for traceless in (False, True):
                coeffs = {
                    n: t
                    for (n, words), t in matrix(net, traceless).items()
                    if words == ((("@", "D", "C") if rev else ("@", "C", "D")),)
                }
                for part, v in components.items():
                    for n, c in coeffs.items():
                        out[traceless, n, part, cell] += (
                            c * w * v.xreplace(swap).subs(SUB)
                        )
    keep = {k: sp.factor(v) for k, v in out.items() if sp.expand(v)}
    for (sl, n, part, cell), v in keep.items():
        if n != 1:
            assert n == -1 and sl and name in ("f Psi", "Psi f", "Psi Psi")
            if part == "HK":
                print("traceless", name, "1/N", cell, v)
            continue
        assert cell == "T1", (name, sl, n, part, cell, v)
        assert sp.expand(v - keep[not sl, n, part, cell]) == 0
    return {tag: v for (sl, n, tag, cell), v in keep.items() if not sl and n == 1}


def integrate(p):
    yc, yw = V.NC.YC, V.NC.YW
    diff = tuple(a - b for a, b in zip(al, be))

    def dot(a, b):
        return sp.I * (a[0] * b[0] + a[1] * b[1])

    sub = {X: dot(diff, B), Y: dot(diff, C)}
    M = {
        "C1": dot(al, B) + dot(be, C),
        "Z": dot(be, B) + dot(be, C),
        "W": dot(al, B) + dot(al, C),
    }
    result = defaultdict(int)
    for (i, j), coeff in sp.Poly(p.subs({y2: 1 - yc - yw, y3: yw}), yc, yw).terms():
        for k, v in corner("T1", i, j).items():
            result[sp.expand(M[k])] += coeff * v
    return {k: sp.factor(e).xreplace(sub) for k, e in result.items() if sp.cancel(e)}


def main(dest=None):
    data = json.loads(Path(__file__).with_name("schemes.json").read_text())

    def old(key):
        return json.loads((ROOT / "stage26" / (key + ".json")).read_text())

    split, combined, gen = map(old, ["split_density", "density", "mcompare"])
    results = {}
    for name in sorted(
        set(split) | set(combined) | set(gen) | {"f f (gauge outputs, matter loops)"}
    ):
        base = name.split(" (")[0]
        pair = base.replace("phib", "phib:P").replace("Psi", "Psi:P")
        key = (
            "f f"
            if name == "f f (gauge outputs, matter loops)"
            else base
            if name.endswith("(matter loops)")
            else name
        )
        d = density(key, data[pair])
        hk = d.pop("HK", 0)
        dr = sp.factor(sum(d.values()))
        assert sp.expand(hk - dr) == 0, (name, hk, dr)
        if key in split:
            assert set(d) == set(split[key]), (name, d, split[key])
            for k, v in split[key].items():
                assert sp.expand(d[k] - sp.sympify(v)) == 0, (name, k, d[k], v)
        if key in combined:
            for expr in ["rho_DR", "rho_HK"]:
                assert sp.expand(dr - sp.sympify(combined[key][expr])) == 0
        result = integrate(dr)
        if name in gen and "G_DR" in gen[name]:
            for label in ["G_DR", "G_HK"]:
                ref = {
                    sp.sympify(k): sp.sympify(v) for k, v in gen[name][label].items()
                }
                assert result.keys() == ref.keys(), (name, label, result, ref)
                for k, v in ref.items():
                    assert (
                        sp.expand(sp.together(result[k] - v).as_numer_denom()[0]) == 0
                    ), (name, label, k, result[k], v)
        results[name] = dict(
            components={k: str(v) for k, v in d.items()},
            rho=str(dr),
            generating={str(k): str(v) for k, v in result.items()},
        )
        print(name, "exponentials", len(result), "total", dr, flush=True)
    artifact = json.dumps(results, indent=1, sort_keys=True) + "\n"
    if dest:
        Path(dest).write_text(artifact)
    else:
        assert Path(__file__).with_name("adjoint.json").read_text() == artifact


if __name__ == "__main__":
    main(*sys.argv[1:])
