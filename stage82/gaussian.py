"""Independent real Gaussian and exterior moments, and noncommuting line algebra."""

from math import factorial
from functools import lru_cache
import sympy as s


@lru_cache(None)
def moment(i, j):
    # Even covariance ((2,1),(1,3)), no matrix inversion.
    if i < 0 or j < 0 or (i + j) % 2:
        return 0
    if not i:
        return 1 if not j else 3 * (j - 1) * moment(0, j - 2)
    return 2 * (i - 1) * moment(i - 2, j) + j * moment(i - 1, j - 1)


def check():
    b, x, y, w = s.symbols("b x y w")
    # w = theta chi, w^2 = 0.  The odd covariance <theta chi> is -2.
    var = x, y, w
    phi = s.Matrix((x, y))
    order = 6
    mu = s.Integer(3)
    fermion = s.Integer(-2)
    quadratic = x * x + x * y - y * y + mu * w
    cubic = 2 * x**3 - x * y * y + y**3 + (x - 4 * y) * w
    counter = 3 * x - 2 * y

    def gaussian(f):
        return sum(
            c * moment(i, j) * fermion**k
            for (i, j, k), c in s.Poly(f, *var).terms()
            if k <= 1
        )

    def direct(f):
        return sum(
            b**n * gaussian(f * quadratic**n) / factorial(n) for n in range(order + 1)
        )

    den = direct(1)
    cov = s.Matrix(((2, 1), (1, 3)))
    V = s.hessian(quadratic, (x, y))
    A = s.eye(2) - b * cov * V
    G = A.inv() * cov
    gf = fermion / (1 + b * mu * fermion)
    gradient = s.trace(G * s.hessian(cubic, (x, y))) / 2 + gf * cubic.diff(w) + counter
    shift = G * gradient.diff(phi) * b
    assert (
        not (gradient.diff(phi) - s.Matrix([gradient.diff(x), gradient.diff(y)]))
        .applyfunc(s.factor)
        .todok()
    )

    def zero(f):
        c = s.Poly(s.cancel(f).as_numer_denom()[0], b)
        assert all(c.nth(i) == 0 for i in range(order + 1)), f

    zero(den**2 * A.det() - (1 + b * mu * fermion) ** 2)
    zero(den * gf - direct(w))
    # Linear input measures the tree attached to a loop, quadratic the pair.
    inputs = (x, y, x * x, x * y, y * y, w, x + 2 * y + x * y - 4 * w)
    for i, op in enumerate(inputs):
        linear = s.Matrix([op.diff(k).subs({x: 0, y: 0}) for k in (x, y)])
        input_ct = b * (1 + i)
        got = direct(op + b * linear.dot(phi) * (cubic + counter) + input_ct)
        predicted = (
            input_ct
            + linear.dot(shift)
            + s.trace(G * s.hessian(op, (x, y))) / 2
            + gf * op.diff(w)
        )
        zero(got - den * predicted)
    print(
        f"graded Gaussian: {len(inputs)} source directions, action and operator CT through b^{order}"
    )

    # A degenerate covariance, with a noncommuting Hessian and both projections.
    V = s.Matrix(((1, 2, -1), (2, 0, 3), (-1, 3, 2)))
    source = s.Matrix(((4, 4, 1), (4, 1, -2), (1, -2, 1)))
    keep = s.eye(3)[:, :2]
    Q = s.Matrix(((0, 1), (1, 2))) / 7
    cut = s.Matrix(((1, -1, 1), (-1, 1, 2), (1, 2, -3)))
    A = s.diag(0, 0, s.Rational(1, 5))
    T = (s.eye(3) - A * V).inv() * keep
    J = keep.T * V * T
    GA = (s.eye(3) - A * V).inv() * A
    GQ = (s.eye(2) - Q * J).inv() * Q
    P = A + keep * Q * keep.T
    assert (s.eye(3) - P * V).det() == (s.eye(3) - A * V).det() * (
        s.eye(2) - Q * J
    ).det()
    assert (s.eye(3) - P * V).inv() * P == GA + T * GQ * T.T
    assert P * V != V * P and T.T * source * T != keep.T * source * keep
    # A different acyclic endpoint inside the cutoff loop.
    Pe = P - A / 3
    G = (s.eye(3) - Pe * V).inv() * Pe
    assert G - T * GQ * T.T != GA
    t = s.Symbol("t")
    vt = V + t * source
    jt = keep.T * vt * (s.eye(3) - A * vt).inv() * keep

    def at0(f):
        return f.diff(t).subs(t, 0)

    assert at0(jt) == T.T * source * T
    full = (s.eye(3) - Pe * vt).det()
    reduced = (s.eye(2) - Q * jt).det()
    assert at0(reduced) / reduced.subs(t, 0) - at0(full) / full.subs(t, 0) == s.trace(
        (G - T * GQ * T.T) * source
    )
    # The canonical vacuum contact is kept out of the singular trace.
    U = (s.eye(3) - Pe * V).inv()
    residue = s.trace(cut * vt * (s.eye(3) - Pe * vt).inv())
    assert at0(residue) == s.trace(source * U * cut * U.T)
    assert at0(residue) != s.trace(source * U.T * cut * U)
    print(
        "two retained slots and one complementary slot: inverse, determinant, ordered cut and nonzero cutoff difference"
    )


if __name__ == "__main__":
    check()
