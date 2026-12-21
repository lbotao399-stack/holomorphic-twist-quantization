"""Stage 38, from the individual BMHV diagrams to exact open-colour equations."""

from pathlib import Path
import json
import sys
import warnings
import sympy as sp

import trees

HERE = Path(__file__).resolve().parent
DERIV = HERE.parent / "stage38" / "deriv_g3"
sys.path.insert(0, str(DERIV / "ghost"))
with warnings.catch_warnings():
    import ghost38 as G

O, BS, A, L = G.O, G.BS, G.A, G.L  # noqa: E741
I, R = sp.I, sp.Rational  # noqa: E741
legs = L.LEGS
lb = legs[0]["L"][2:]
p = [leg["p"][:2] for leg in legs[:3]]
V = [leg["V"][:2] for leg in legs[:3]]
assert G.LBN0 == list(lb)


def combine(*args):
    out = {}
    for coefficient, table in args:
        for colour, value in table.items():
            out[colour] = out.get(colour, 0) + coefficient * value
    out = {k: sp.expand(v) for k, v in out.items()}
    assert all(not v.has(sp.Float) for v in out.values())
    return {k: v for k, v in out.items() if v != 0}


def element(op, order):
    data = A.me(op, G.EXT2 if order == 2 else G.EXT3)
    return combine((1, trees.reduce_colours(data)))


def inputs(word, b):
    tag = {"0": "-_-", "A": f"{b}_-", "B": f"-_{b}"}[word]
    for order in (2, 3):
        gh = json.loads((DERIV / "ghost/out" / f"gh{order}_{tag}.json").read_bytes())
        assert gh == {"E": {}, "D0": {}, "n_nonzero_entries": 0}
    g2, g3 = A.files(word, b)
    tables = []
    for order, fam in [(2, g2), (3, g3)]:
        if word != "0" or order == 3:
            assert not json.loads(
                (DERIV / "out" / f"g{order}_{tag}.json").read_bytes()
            )["D0"]
        total, one, two = A.load_total(fam)
        assert not L.add_cdict(L.add_cdict(total, one, -1), two, -1)
        keep = set(lb + p[0])
        for j in range(1, order):
            keep.update(p[j] + V[j])
        assert all(not v.has(sp.Float) and v.free_symbols <= keep for v in two.values())
        tables.append(combine((1, trees.reduce_colours(two))))
    return tables


def lift(word, b):
    # Rebuild the symmetrized lift using rationals before any multiplication.
    f, nab, spinor = BS.f, BS.nab, BS.lb

    def pair(x, y, a):
        return O.scale(BS.epair(x, y, BS.c4), a)

    def df(a):
        return nab(f(), a)

    def ddf(a):
        return O.scale(O.add(nab(df(a), b), nab(df(b), a)), R(1, 2))

    def dl(a):
        return O.scale(O.add(nab(spinor(a), b), nab(spinor(b), a)), R(1, 2))

    if word == "0":
        return O.add(pair(df, spinor, -R(1, 2)), pair(spinor, df, R(1, 2)))
    w1, w2 = (R(1, 3), R(1, 6)) if word == "A" else (R(1, 6), R(1, 3))
    return O.add(
        pair(ddf, spinor, -w1),
        pair(df, dl, -w2),
        pair(dl, df, w1),
        pair(spinor, ddf, w2),
    )


def evaluate(table, b):
    """Only V2 carries momentum. Exchange both the slots and the open colours."""
    c = 1 - b
    zero = {v: 0 for v in lb + V[1] + V[2] + p[0] + p[1] + p[2]}
    one = {**zero, lb[c]: 1, V[1][b]: 1, V[2][c]: 1, p[2][b]: 1}
    two = {**zero, lb[b]: 1, V[1][c]: 1, V[2][c]: 1, p[2][b]: 1}
    flip = str.maketrans("CD", "DC")
    return combine(
        (1, {k: v.xreplace(one) for k, v in table.items()}),
        (-1, {k.translate(flip): v.xreplace(two) for k, v in table.items()}),
    )


def solve_e(word, b, y2):
    """Each coefficient is fixed from a four-colour word ending in B."""
    basis = A.E_basis(word, b)
    cols = [element(op, 2) for _, op in basis]
    symbols = sp.symbols("e0:" + str(len(cols)))
    residual = combine(
        (1, y2), *((-x, col) for x, col in zip(symbols, cols, strict=True))
    )
    eq = [
        c
        for v in residual.values()
        for c in sp.Poly(v, *lb, *V[1], *p[0], *p[1]).coeffs()
    ]
    (solution,) = sp.linsolve(eq, symbols)
    assert all(c.is_Rational for c in solution)
    op = O.add(*(O.scale(t, x) for x, (_, t) in zip(solution, basis, strict=True)))
    assert element(op, 2) == y2
    return solution, element(op, 3)


def representatives(word, b):
    terms = {}
    if word != "0":
        for perm in BS.PERMS:
            op = BS.tri_sum(BS.wch_lorentz(b)[7][1], BS.chain_col(perm))
            terms[perm] = element(op, 3)
    return terms


def extract(terms, table, b):
    """Read all six coefficients from a single antisymmetric polarization."""
    projected = evaluate(table, b)
    names = str.maketrans("xyz", "DCE")
    coeffs = {}
    for perm, data in terms.items():
        p1, q1, m1 = perm.translate(names)
        test = evaluate(data, b)
        assert test == trees.expand(trees.chain(p1, q1, m1))
        c = projected.get(p1 + m1 + q1 + "B", 0)
        if c:
            coeffs[perm] = c
    rep = combine(*((a, terms[name]) for name, a in coeffs.items()))
    assert projected == evaluate(rep, b)
    return coeffs, rep


def rotation_op(word, b):
    """Attach the connection directly to the indicated index of the zero-jet lift."""

    def colour(x, y, z):
        u, w = O.fresh(), O.fresh()
        if word == "A":
            return [("F", "A", x, u), ("F", u, y, w), ("F", w, "B", z)]
        return [("F", "B", x, u), ("F", "A", y, w), ("F", w, u, z)]

    t1 = BS.tri_sum(lambda a, c: (O.Vp(b), BS.nab(BS.f(), a), BS.lb(c)), colour)
    t2 = BS.tri_sum(lambda a, c: (O.Vp(b), BS.lb(a), BS.nab(BS.f(), c)), colour)
    return O.add(O.scale(t1, -R(1, 2)), O.scale(t2, R(1, 2)))


def rotation(word, b):
    return element(rotation_op(word, b), 3)


def z_and_cov_op(word, b):
    assert word in ("A", "B")
    lor = G.Zlb_lorentz(b)
    coefs = [
        ("Z_lb[d on V, b on d]", -R(5, 12)),
        ("Z_lb[d on V, b on V]", R(1, 2)),
        ("Z_lb[d on L, b on d]", R(1, 6)),
    ]
    ops = []
    for name, a in coefs:
        pair = G.two_letter(G.Vletter, G.Lletter, lor[name], "FF_ue_Xd")
        ops.append(O.scale(G.pairs_Z(word, pair), a))
    cov = dict(BS.cov_exact(b))
    a = R(1, 6) if word == "A" else -R(1, 6)
    ops.extend(
        [
            O.scale(cov["Qex[F_Axu F_uBy] f [lb_b, f]"], a),
            O.scale(cov["Qex[F_Axu F_uBy] [lb_b, f] f"], -a),
        ]
    )
    return O.add(*ops)


def z_and_cov(word, b):
    return {} if word == "0" else element(z_and_cov_op(word, b), 3)


def divide_e(table, degree):
    """Divide the full three-leg symbol by E_lin in the polynomial ring."""
    elin = I * (p[0][0] * lb[1] - p[0][1] * lb[0])
    variables = lb + V[1] + V[2] + p[0] + p[1] + p[2]
    quotient = {}
    for k, v in table.items():
        q, r = sp.div(v, elin, *variables, domain="QQ_I")
        assert r == 0, (k, r)
        assert sp.expand(elin * q - v) == 0
        for m, _ in sp.Poly(q, *variables).terms():
            assert (sum(m[:2]), sum(m[2:4]), sum(m[4:6]), sum(m[6:])) == (
                0,
                1,
                1,
                degree,
            )
        quotient[k] = q
    return quotient


def control(raw, pair, b):
    left, right = evaluate(raw, b), evaluate(pair, b)
    assert right
    k = next(iter(right))
    a = left[k] / right[k]
    assert a == R(1, 4) and not combine((1, left), (-a, right)), (a, left, right)
    return a


def check(word, b, data, kappa=None):
    D2, D3 = data
    op = lift(word, b)
    y2 = combine((1, D2), (-1, element(op, 2)))
    y3 = combine((1, D3), (-1, element(op, 3)))
    pair = element(G.pairs_P(word, b), 3)
    solution, e3 = solve_e(word, b, y2)
    y3 = combine((1, y3), (-1, e3))
    if word == "0":
        kappa = control(y3, pair, b)
    y3 = combine((1, y3), (-kappa, pair))
    coeffs, rep = extract(representatives(word, b), y3, b)
    if word != "0":
        assert not combine((1, rep), (1, rotation(word, b)))
    z = z_and_cov(word, b)
    assert not evaluate(z, b)
    remainder = combine((1, y3), (-1, rep), (-1, z))
    q = divide_e(remainder, int(word != "0"))
    print(
        word, b, "P", kappa, "E", solution, "L8", coeffs, "X2 words", len(q), flush=True
    )
    return kappa


if __name__ == "__main__":
    trees.check()
    kappa = check("0", 0, inputs("0", 0))
    for word, b in (("A", 0), ("B", 0), ("A", 1), ("B", 1)):
        check(word, b, inputs(word, b), kappa)
