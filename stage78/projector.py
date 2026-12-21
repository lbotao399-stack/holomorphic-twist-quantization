"""Two chiral components and a right inverse of the scalar top component."""

from collections import Counter, defaultdict
from itertools import product
from jets import rank


def act(z, op, index=0):
    answer = Counter()
    for w, c in z.items():
        sign = 1
        for i, (x, y, e) in enumerate(w):
            u = [x, y, e]
            if op == "Q" and e:
                u[2] = 0
                u[index] += 1
                weight = sign
            elif op == "H" and not e and u[index]:
                weight = sign * u[index]
                u[2] = 1
                u[index] -= 1
            elif op == "E" and y:
                weight = y
                u[1] -= 1
                u[0] += 1
            else:
                sign *= (-1) ** e
                continue
            row = w[:i] + (tuple(u),) + w[i + 1 :]
            answer[row] += weight * c
            sign *= (-1) ** e
    return {k: v for k, v in answer.items() if v}


def states(q):
    return [(i, q + 1 - i - e, e) for e in (0, 1) for i in range(q + 2 - e)]


def check(q):
    inputs = defaultdict(list)
    for w in product(*(states(i) for i in q)):
        x, y, e = map(sum, zip(*w))
        if x == y:
            inputs[e].append(w)
    total = closed = 0
    for e, words in inputs.items():
        constraints = defaultdict(Counter)
        residual = defaultdict(Counter)
        for i, w in enumerate(words):
            x = sum(a for a, _, _ in w)
            m = e + x
            start = {w: 1}
            for index in (0, 1, 2):
                y = act(start, "Q", index) if index != 2 else act(start, "E")
                for row, v in y.items():
                    constraints[index, row][i] += v
            p = act(act(start, "H", 1), "H", 0)
            p = act(act(p, "Q", 0), "Q", 1)
            residual[w][i] -= m * (m + 1)
            for row, v in p.items():
                residual[row][i] += v
        a = rank(constraints.values())
        assert rank([*constraints.values(), *residual.values()]) == a
        total += len(words)
        closed += len(words) - a
    return total, closed


def main():
    tests = [(0,) * i for i in range(1, 8)]
    tests.extend(
        [
            (0, 1, 1, 2),
            (1, 2, 3),
            (2, 2, 2, 2),
            (0, 0, 1, 1, 2),
            (0, 1, 2, 3),
            (3, 3),
            (2, 4),
        ]
    )
    data = [check(q) for q in tests]
    print(
        "doublet tensors / weight-zero columns / joint scalar kernel",
        len(data),
        sum(x for x, _ in data),
        sum(y for _, y in data),
    )
    # The first invariant is the determinant of the two undotted momenta.
    w = ((0, 0, 1), (0, 0, 1))
    p = act(act({w: 1}, "Q", 0), "Q", 1)
    assert p == {((1, 0, 0), (0, 1, 0)): 1, ((0, 1, 0), (1, 0, 0)): -1}
    assert act(act(p, "H", 1), "H", 0) == {w: 2}
    print("two lowest doublets, primitive denominator", 2)


if __name__ == "__main__":
    main()
