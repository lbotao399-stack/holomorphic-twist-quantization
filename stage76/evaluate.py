"""Evaluate a pair contracted with the invariant metric of pure SU(2)."""

import argparse
import json
from split import Covariant
from translation import add, sp, su2, word
from compare import b, c


def symbol(value):
    name, p, q = value.split(",")
    if name not in ("f", "c") or min(int(p), int(q)) < 0:
        raise ValueError(value)
    if name == "c" and int(p) + int(q) == 0:
        raise ValueError("Use a differentiated ghost")
    return lambda i: (b if name == "f" else c)(i, int(p), int(q))


def output(data):
    rows = [
        [[[("f" if a == "b" else a), j, p, q] for a, j, p, q in w], str(v)]
        for w, v in sorted(data.items())
    ]
    return (
        "[\n"
        + ",\n".join(json.dumps(row, separators=(",", ":")) for row in rows)
        + "\n]\n"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("first", type=symbol)
    parser.add_argument("second", type=symbol)
    args = parser.parse_args()
    if args.n < 0:
        parser.error("The loop order must be nonnegative")
    G = Covariant(su2(sp.Symbol("g")))
    x = add(*(word(args.first(i), args.second(i)) for i in range(3)))
    print(output(G.Q(args.n, x)), end="")


if __name__ == "__main__":
    main()
