"""Solve the two translation equations on invariant ordered tensors.

The input is represented before taking the graded permutation quotient.  Average
over all choices of the distinguished slots to descend to a local word.
"""

from functools import lru_cache
from itertools import permutations
from rotation import average
from translation import Jets, add, apply, contraction, sp, times, word


def shifted(w, k, i, n):
    a = list(w[k])
    a[2 + i] += n
    assert min(a[2:]) >= 0
    return w[:k] + (tuple(a),) + w[k + 1 :]


class Solve:
    """Solve delta_i X=A_i, or only i=0 with the second component unspecified."""

    def __init__(self, transport, rhs):
        self.transport = transport
        self.rhs = rhs
        self.term = lru_cache(8192)(self.term)
        self.value = lru_cache(4096)(self.value)

    def value(self, w):
        if not w:
            return {}
        labels = range(len(w))
        choices = [(k, None) for k in labels if w[k][0] != "c"]
        if not choices:
            choices = list(permutations(labels, 2))
        if not choices:
            raise ValueError("Resolve the invariant single central ghost separately")
        return times(
            sp.Rational(1, len(choices)), add(*(self.term(w, k, j) for k, j in choices))
        )

    def total(self, w, k, j, i):
        return add(
            self.transport(i, self.term(w, k, j)), times(-1, self.rhs(i, word(*w)))
        )

    def term(self, w, k, j):
        # When every factor is a positive ghost jet: x is j, y is k.
        p, q = w[k][2:]
        if p + q > int(j is not None):
            i = int(not p)
            z = shifted(w, k, i, -1)
            return add(
                self.total(z, k, j, i),
                *(
                    times(-1, self.term(shifted(z, pos, i, 1), k, j))
                    for pos in range(len(w))
                    if pos != k
                ),
            )
        if j is None or q or w[j][3] == 0 or sum(w[j][2:]) == 1:
            return {}
        # x^alpha x_1 y_0 = x^alpha x_0 y_1 + (x+y)_1 x^alpha y_0
        #                                             - (x+y)_0 x^alpha y_1.
        v = shifted(w, j, 1, -1)
        u = shifted(shifted(v, k, 0, -1), k, 1, 1)

        def pair(t, i):
            return add(
                self.total(t, k, j, i),
                *(
                    times(-1, self.term(shifted(t, pos, i, 1), k, j))
                    for pos in range(len(w))
                    if pos not in (j, k)
                ),
            )

        return add(
            self.term(shifted(u, j, 0, 1), k, j), pair(v, 1), times(-1, pair(u, 0))
        )

    def __call__(self, x):
        return apply(self.value, x)


def H(i, x):
    return apply(lambda w: contraction(i, w), x)


class Covariant(Jets):
    """The all-degree conjugation on the complement of the central one-letter rows."""

    def __init__(self, ordinary):
        super().__init__(ordinary)
        self.Z = Solve(self.T, lambda i, x: {} if i else H(0, H(1, x)))
        self.Y = Solve(self.T, self.closed)
        self.raw = lru_cache(4096)(self.raw)
        self.change = lru_cache(4096)(self.change)

    def T(self, i, x):
        return self.translate(0, i, x)

    def closed(self, i, x):
        if not i:
            return H(0, x)
        return add(H(1, x), times(-1, self.s(0, self.Z(x))), self.Z(self.s(0, x)))

    def change(self, w):
        if sum(p + q for _, _, p, q in w) < 2:
            return {}
        return average(self.raw, w)

    def raw(self, w):
        m = sum(p + q for _, _, p, q in w)
        if m < 2:
            return {}
        x = word(*w)
        a = add(self.s(0, self.Y(x)), self.Y(self.s(0, x)))
        assert all(sum(p + q for _, _, p, q in t) <= m - 2 for t in a)
        return times(-1, a)

    def U(self, x):
        return add(x, apply(self.change, x))

    def inverse(self, x):
        answer = x
        for _ in range(
            max((sum(p + q for _, _, p, q in w) for w in x), default=0) // 2
        ):
            x = times(-1, apply(self.change, x))
            if not x:
                break
            answer = add(answer, x)
        return answer

    def Q(self, n, x):
        return self.U(self.s(n, self.inverse(x)))
