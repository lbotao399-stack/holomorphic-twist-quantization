"""Three double integrals suffice for all polynomials in the incoming plus jets."""

from functools import cache
from rectangle import K, QQ, H, L, D, Pi2, log, dilog, bin, zero, one
from moments import scales


def endpoint(x):
    return dilog(-1 / x) - log(QQ(2)) * log(x) + dilog(-x / 2) - dilog(-x)


fan = dilog(-H) - dilog(-QQ(1, 3))
rail = dilog(-H) - dilog(-one) - dilog(-QQ(1, 4)) + dilog(-QQ(1, 3))
bubble = endpoint(QQ(1, 3)) - endpoint(H)

periods = (K.one, L[2], L[3], L[5], L[7], fan, rail, bubble)


def coefficients(v):
    # D1_7 occurs only in bubble, Pi2 only in rail, D1_4 in fan.
    parts = []
    for i, p in [
        (7, D[QQ(1, 7)]),
        (6, Pi2),
        (5, D[QQ(1, 4)]),
        (4, L[7]),
        (3, L[5]),
        (2, L[3]),
        (1, L[2]),
        (0, K.one),
    ]:
        mon = next(iter(p))
        coef = v.get(mon, zero) / periods[i][mon]
        parts.append(coef)
        v -= coef * periods[i]
    assert not v, v
    return tuple(reversed(parts))


def residues(table):
    """Simple residues at H=0 and H=-1 after retaining the x or y pole."""
    r = [zero] * 4
    for (a, b, e, d, n, o), v in table.items():
        for i, (left, k) in enumerate(((a + n, b + o - e), (b + o, a + n - e))):
            if left != -1:
                continue
            assert k >= -1
            if k == -1:
                r[2 * i] += v
            if d:
                r[2 * i + 1] += v * bin(k, d - 1) * (-1) ** ((k - d + 1) % 2)
    return r


def predict(g, h, c, m):
    """Double-integral coefficients without evaluating the rectangle."""
    data = [residues(d) for x, y, d in scales(g, h, c, m)]
    a, b, d, e = data[0]
    if h == 0 and c == 1:
        assert not (a or d)
        return b + e, zero, zero
    if h == 0 and c in (3, 4) and m is not None:
        assert a == -b and d == -e
        assert not (a if c == 3 else d)
        assert data[1] == [-x for x in data[0]]
        return zero, a + d, zero
    if h == 1 and c == 4 and m is not None:
        assert a == -b and not (d or e)
        assert data[1] == [-x for x in data[0]]
        return zero, zero, a
    assert not any(any(row) for row in data), (h, c, m, data)
    return (zero,) * 3


@cache
def log_interval(n):
    # 2*atanh((n-1)/(n+1)), rounded only by truncating a positive series.
    a = (n - 1) / (n + 1)
    N = 96
    value = sum((2 * a ** (2 * j + 1) / (2 * j + 1) for j in range(N)), zero)
    return value, value + 2 * a ** (2 * N + 1) / ((2 * N + 1) * (1 - a * a))


@cache
def li_interval(x):
    if x < 0:
        # All needed negative arguments reduce to a positive argument below one.
        a, b = li_interval(x / (x - 1))
        left, r = log_interval(1 - x)
        return -b - r * r / 2, -a - left * left / 2
    if x == 0:
        return zero, zero
    assert 0 < x < 1
    N = 192
    s = sum((x**j / (j * j) for j in range(1, N + 1)), zero)
    return s, s + x ** (N + 1) / ((N + 1) ** 2 * (1 - x))


@cache
def generator(k):
    if k == 0:
        a, b = li_interval(-one)
        return -12 * b, -12 * a
    if k <= 7:
        return log_interval(QQ((2, 3, 5, 7, 11, 13, 17)[k - 1]))
    return li_interval(next(x for i, x in enumerate(D) if i == k - 8))


@cache
def value_range(key):
    lo = hi = one
    for k, n in enumerate(key):
        if not n:
            continue
        a, b = generator(k)
        assert 0 < a <= b
        lo *= a**n
        hi *= b**n
    return lo, hi


def signed(v):
    """A genuine enclosure over the rationals before reporting any nonzero."""
    lo = hi = zero
    for key, cf in v.items():
        a, b = value_range(key)
        if cf < 0:
            a, b = b, a
        lo += a * cf
        hi += b * cf
    if not v:
        return 0
    assert lo > 0 or hi < 0, v
    return 1 if lo > 0 else -1
