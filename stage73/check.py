"""Fast exact reduction from stored symbols. Use --graphs for every contraction."""

from argparse import ArgumentParser
import json
from pathlib import Path
import sympy as sp

import top
import sectors
import moments
import cubic
import powers
import product_rule

HERE = Path(__file__).resolve().parent


def read(pair, b, n, name):
    file = HERE / "out" / f"{pair}{b}_{n}{name}.json"
    row = {k: sp.sympify(v) for k, v in json.loads(file.read_bytes()).items()}
    assert all(not v.has(sp.Float) and k.endswith("B") for k, v in row.items())
    return row


def test(b, fresh):
    vf = read("Vf", b, 3, "0")
    if fresh:
        assert top.test("Vf", b, 3)["0"] == vf
    cubic.vf_test(b, vf)
    for n in (4, 5):
        rows = {word: read("ff", b, n, word) for word in ("A", "B")}
        if fresh:
            generated = top.test("ff", b, n)
            if n == 4:
                zero = generated.pop("0")
                assert powers.last(
                    powers.symbol(powers.completion(), n)
                ) == powers.combine((1, zero), (-1, powers.target("0", b, n)))
            assert rows == generated
        if n == 4:
            q = {w: cubic.check_quartic(b, w, rows[w]) for w in rows}
        else:
            for w in rows:
                cubic.check_quintic(b, w, rows[w], q[w])
    for word in ("A", "B"):
        for n in range(3, 6):
            product_rule.check(word, b, n)
        print(word, b, "connection product verified at g^3, g^4, g^5", flush=True)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--graphs", action="store_true")
    args = parser.parse_args()
    if args.graphs:
        sectors.main()
        moments.vf()
        for n in (2, 3, 4):
            moments.test(n)
    powers.test0()
    for b in (0, 1):
        test(b, args.graphs)


if __name__ == "__main__":
    main()
