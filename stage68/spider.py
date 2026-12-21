"""Contract all arm placements and compare with an independently built cycle matrix."""

from arms import Arm, I, Matrix, sp, zeros, sqrt2, centre, parameters, pair
from itertools import product
from random import Random
from math import prod


def shapes(n):
    if n == 0:
        yield ()
    for k in range(1, n + 1):
        for rest in shapes(n - k):
            yield (k, *rest)


def symbolic():
    for n in range(1, 4):
        tip = parameters("p")
        tip[4:, 0] = zeros(2, 1)
        qs = [parameters(z) for z in "xyz"[:n]]
        arm = Arm(tip, qs)
        order = tuple(range(n))
        for pos in (None, *order):
            arm.verify(order, pos)
        print(
            "Independent open momenta,",
            n,
            "sites,",
            n + 1,
            "scalar or conversion positions",
            flush=True,
        )


def network(lengths, rng, free=True):
    n = sum(lengths)
    t = [rng.randint(1, 9) for _ in range(n + 1)]
    u = [rng.randint(1, 9) for _ in range(n)]
    B = zeros(n + 1, n)
    P = zeros(n + 1, 6)
    if free:
        P[0, 0:2] = Matrix([[7, -5]])
    seqs = []
    j = 0
    for i, length in enumerate(lengths):
        seqs.append(tuple(reversed(range(j, j + length))))
        parent = 0
        for _ in range(length):
            B[parent, j] = 1
            parent = j + 1
            B[parent, j] = -1
            j += 1
        P[j, 0:2] = Matrix([[1, i + 1]])
    T = sp.diag(*t)
    K = sp.diag(*u) + B.T * T * B
    rails = -K.inv() * B.T * T * P
    hats = zeros(n, 2)
    for j in range(n):
        rails[j, 2:4] = Matrix([[rng.randint(-4, 4), rng.randint(-4, 4)]])
        hats[j, :] = Matrix([[rng.randint(1, 4), rng.randint(-6, 6)]])
    rails[:, 4:] = hats
    Q = P + B * rails
    assert not any((B.T * T * Q + sp.diag(*u) * rails)[:, :2])
    energy = sp.trace(hats.T * K * hats)
    assert energy == sum(t[j] * pair(Q[j, :].T, Q[j, :].T) for j in range(n + 1)) + sum(
        u[j] * pair(rails[j, :].T, rails[j, :].T) for j in range(n)
    )
    return (
        Q[0, :].T,
        [Q[j + 1, :].T for j in range(n)],
        [(P[seq[0] + 1, :].T, seq) for seq in seqs],
        energy / t[0],
    )


def rational():
    rng = Random(6801)
    for n in range(1, 6):
        counts = [0] * 6
        for lengths in shapes(n):
            q0, qs, edges, energy = network(lengths, rng)
            arms = []
            for tip, seq in edges:
                arm = Arm(tip, qs)
                arms.append([arm.verify(seq, pos) for pos in (None, *seq)])
            for current in product(*arms):
                vals = centre(q0, current)
                answer = I * sqrt2 * energy * prod(w for _, w, _ in current)
                assert not sp.expand(sum(vals) - answer), (n, lengths, vals, answer)
                assert answer
                counts[0] += 1
                for j, x in enumerate(vals, 1):
                    counts[j] += bool(x)
        print(
            n,
            "loops, placements / auxiliary / operator / rigid / two gauge blocks",
            *counts,
            flush=True,
        )
    for n in range(2, 6):
        q0, qs, edges, energy = network((1,) * n, rng, False)
        rows = [Arm(tip, qs).verify(seq, seq[0]) for tip, seq in edges]
        assert not sp.expand(
            sum(centre(q0, rows)) - I * sqrt2 * energy * prod(w for _, w, _ in rows)
        )
    print("Two through five converted arms with no free central legs")


if __name__ == "__main__":
    symbolic()
    rational()
