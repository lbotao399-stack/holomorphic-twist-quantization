"""Exact fundamental matrix-unit check of every full colour map."""

from pathlib import Path
import json
import sys
import numpy as np
from matrix_traces import matrix


def direct(net, n, sl):
    eye = np.eye(n, dtype=np.int64)
    gen = n * np.eye(n * n, dtype=np.int64).reshape((n * n, n, n))
    if sl:
        gen -= np.einsum("i,jk->ijk", eye.flatten(), eye)
    dual = gen.transpose((0, 2, 1))
    # Each of the eight matrix factors is scaled by n to avoid divisions.
    # All sums have at most n^13 terms with absolute value <= 4*n^8.
    assert 4 * n**21 < 2**63
    subs = []
    data = []
    for k, f in enumerate(net[0]):
        if f[0] == "r":
            _, _, a, i, j = f
            u, v, w = i, a, j
        else:
            _, u, v, w = f

        def slot(s):
            return dual if s in ("A", "B") or (s == "x0" and k == 0) else gen

        def triple(m, r, t):
            return np.einsum("aij,bjk,cki->abc", slot(m), slot(r), slot(t))

        tensor = triple(u, v, w) + (-1 if f[0] in ("F", "r") else 1) * triple(
            u, w, v
        ).transpose((0, 2, 1))
        subs.append("".join("X" if tag == "x0" else tag for tag in (u, v, w)))
        data.append(tensor)
    expr = ",".join(subs) + ",Aij,Bjk->CDik"
    actual = np.einsum(expr, *data, gen, gen, optimize=True)
    if (sl and n == 2 and any(f[0] == "Yb" for f in net[0])) or n == 1:
        assert not actual.any()
    expected = np.zeros_like(actual)
    for (power, words), c in matrix(net, sl).items():
        # C,D remain scaled by n; six matrices have been removed.
        val = c * n ** (6 + power)
        assert isinstance(val, int)
        letters = "".join("".join(w) for w in words).replace("@", "")
        assert sorted(letters) == ["C", "D"]
        for ci, cm in enumerate(gen):
            for di, dm in enumerate(gen):
                term = val * eye
                for w in words:
                    open_word = w[0] == "@"
                    z = eye
                    for letter in w[int(open_word) :]:
                        z = z @ (cm if letter == "C" else dm)
                    term = term @ z if open_word else term * np.trace(z)
                expected[ci, di] += term
    assert np.array_equal(actual, expected), (n, sl, net, actual - expected)
    return actual.size


def main(dest=None):
    data = json.loads(Path(__file__).with_name("schemes.json").read_text())
    nets = sorted(
        {
            (tuple(map(tuple, row["network"])), tuple(map(tuple, row["deltas"])))
            for rows in data.values()
            for row in rows
        }
    )
    output = []
    for net in nets:
        assert not net[1] and len(net[0]) == 2
        item = {"network": net[0]}
        for sl in (False, True):
            item["sl" if sl else "gl"] = [
                dict(rank_power=n, traces=["".join(w) for w in words], coefficient=c)
                for (n, words), c in sorted(matrix(net, sl).items())
            ]
        output.append(item)
    for sl in (False, True):
        for n in (2, 3, 4) if sl else (1, 2, 3, 4):
            count = sum(direct(net, n, sl) for net in nets)
            print(
                "sl" if sl else "gl",
                n,
                "networks",
                len(nets),
                "matrix entries",
                count,
                flush=True,
            )
    artifact = json.dumps(output, indent=1, sort_keys=True) + "\n"
    if dest:
        Path(dest).write_text(artifact)
    else:
        assert Path(__file__).with_name("finite.json").read_text() == artifact


if __name__ == "__main__":
    main(*sys.argv[1:])
