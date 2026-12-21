"""Cubic finite pair calculation in the six open colour chains."""

from powers import G, I, O, R, V, combine, last, lb, lower, p, reduce_order, sp, symbol


from two_site import BS


def W(perm, b, u="A", other="B"):
    def colours(x, y, z):
        terms = BS.chain_col(perm)(x, y, z)
        return [tuple({"A": u, "B": other}.get(i, i) for i in row) for row in terms]

    return BS.tri_sum(lambda a, c: (O.Vp(b), O.Vp(a), BS.lb(c)), colours)


def z3(perm, b):
    def op(u, other):
        return W(perm, b, u, other)(None)

    return op


def columns(word, b, n):
    if word == "Vf":
        return [last(symbol(W(perm, b), n)) for perm in BS.PERMS]
    return [last(symbol(G.pairs_Z(word, z3(perm, b)), n)) for perm in BS.PERMS]


def solve(y, cols, n):
    unknowns = sp.symbols("x:6")
    d = combine((1, y), *((-x, t) for x, t in zip(unknowns, cols, strict=True)))
    variables = (*lb, *[x for v in V[1:n] for x in v], *[x for v in p[:n] for x in v])
    eq = set(c for z in d.values() for c in sp.Poly(z, *variables).coeffs())
    solutions = sp.linsolve(list(eq), unknowns)
    return solutions


def vf_pair(b):
    P = G.two_letter(G.Vletter, G.Lletter, G.P_lorentz(), "FF_ue_Xd")
    return last(symbol(G.rot_times("A", P, "B", O.Vp(b)), 3))


def z_coeff():
    return (0, R(11, 24), -R(1, 12), -R(7, 12), 0, 0)


def lambda_coeff():
    return (R(1, 8), R(3, 8), 0, -R(1, 2), -R(1, 4), R(1, 4))


def linear(c, cols):
    return combine(*zip(c, cols, strict=True))


def vf_test(b, raw):
    # lambda-pair is in engine pair units. At this order the derivative
    # of P has no cubic term, hence (partial c, f) gives -Z_3.
    cols = columns("Vf", b, 3)
    res = combine((I / 2, raw), (-R(1, 4), vf_pair(b)), (-1, linear(z_coeff(), cols)))
    assert solve(combine((-R(1, 2), res)), cols, 3) == sp.FiniteSet(lambda_coeff())
    assert not combine((1, res), (2, linear(lambda_coeff(), cols)))
    print("Vf", b, "cubic lambda pair", lambda_coeff(), flush=True)


def check_quartic(b, word, raw):
    previous = lower(word, b)
    cols = columns(word, b, 4)
    q, r = reduce_order(raw, word, b, 4, previous)
    derived = solve(r, cols, 4)
    assert derived == sp.FiniteSet(z_coeff()), derived
    y = combine((1, raw), (-1, linear(z_coeff(), cols)))
    full, rem = reduce_order(y, word, b, 4, previous)
    assert not rem and q == full and len(full) == 24
    print(word, b, "g4 Z", z_coeff(), "E multipliers", len(full), flush=True)
    return full


def check_quintic(b, word, raw, previous):
    cols = columns(word, b, 5)
    y = combine((1, raw), (-1, linear(z_coeff(), cols)))
    q, r = reduce_order(y, word, b, 5, previous)
    assert not q and not r
    assert len(raw) == 120 and len(y) == 120
    # Negative controls. Neither Z_3 nor nonlinear completion of E can be dropped.
    assert reduce_order(raw, word, b, 5, previous)[1]
    assert reduce_order(y, word, b, 5, {})[1]
    print(word, b, "g5 residual 0, both omitted-term controls nonzero", flush=True)
