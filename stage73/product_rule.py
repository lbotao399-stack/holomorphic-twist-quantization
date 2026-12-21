"""Compute the spectator term from the zero-jet graphs in the trace basis."""

import json
from functools import cache
from collections import defaultdict
from powers import (
    A,
    G,
    R,
    V,
    p,
    last,
    letters,
    symbol,
    completion,
    combine,
    rotation_op,
    two_site,
)


@cache
def zero(n):
    if n == 4:
        table = json.loads((G.T.S36 / "out/ff4_offshell.json").read_bytes())["g4_LVVV"]
    else:
        table = A.files("0", 0)[n - 2]
    corrected = combine(
        (1, last(two_site(table))),
        (-R(1, 4), last(symbol(G.pairs_P("0", 0), n))),
    )
    return corrected


def multiply(word, b, n, table):
    """Distinguish the new spectator from all n-2 old vector slots."""
    out = defaultdict(int)
    for j in range(1, n):
        other = [i for i in range(1, n) if i != j]
        rename = str.maketrans(letters[1 : n - 1], "".join(letters[i] for i in other))
        fields = {
            x: y
            for i, h in enumerate(other, 1)
            for key in (V, p)
            for x, y in zip(key[i], key[h], strict=True)
        }
        for k, value in table.items():
            assert k.endswith("B")
            old = k.translate(rename)
            if word == "A":
                new, sign = letters[j] + old, 1
            else:
                new, sign = old[:-1] + letters[j] + "B", -1
            out[new] += sign * V[j][b] * value.xreplace(fields)
    return combine((1, out))


def check(word, b, n):
    # The V-f corrections are already zero on their own slots.
    active = multiply(word, b, n, zero(n - 1))
    exact = multiply(word, b, n, last(symbol(completion(), n - 1)))
    rotation = last(symbol(rotation_op(word, b), n))
    assert active == combine((1, rotation), (1, exact))
    assert rotation and active
    return active, exact
