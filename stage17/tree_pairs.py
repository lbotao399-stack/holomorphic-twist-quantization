"""Read the fan comparison from the tree vertex and the pulled-back BV pairing."""
from itertools import product
import sympy as sp

from phys import v1, v2
from entries import LETTERS, Setup, bracket, w1, w2


def action_and_pairing():
    su = Setup(True)
    extra = su.extra_vertices()
    action = {}
    for x in LETTERS:
        column = bracket(extra["Sp0"], extra["I3"], su.letter(x, "-p0"))
        row = {}
        for mon, value in column.items():
            word = tuple(u.split("(")[0] for u in su.word(mon).split())
            assert len(word) == 2 and word not in row
            row[word] = value.sym()
            assert not row[word].free_symbols
        action[x] = row
    # The columns have DH desc_i(x) = w_i x. Use the contraction already
    # fixed by the Stage 1 free gauge, with numerator a(v) = G_H.
    descendants = {}
    for x, (kind, slot, _, _) in LETTERS.items():
        block = su.ds[kind]
        for i, (w, v) in enumerate(zip((w1, w2), (v1, v2))):
            column = block["a"][:, slot].diff(v)
            assert (block["DH"] * column - w * sp.eye(8)[:, slot]).applyfunc(sp.expand).is_zero_matrix
            descendants[x, i] = column
    pairs = {}
    for x, y in product(LETTERS, repeat=2):
        kind, _, _, parity = LETTERS[x]
        if kind != LETTERS[y][0]:
            continue
        om = su.ds[kind]["OmH"]
        val = (-1)**(1 + parity) * (descendants[x, 0].T * om * descendants[y, 1])[0]
        if val:
            pairs[x, y] = val
    return action, pairs


def comparison(letters, bracket_table, xs, g1, lam):
    tree, pairs = action_and_pairing()
    # x_g=x_b=1 as in the historical output. The one parameter x_c stays free.
    scale = tree["c"]["c", "c"] * xs["c"]
    beta = scale / tree["b"]["g", "be"]
    potential = tree["be"]["g", "g"] / (scale * beta)
    edge = pairs["c", "b"] / xs["c"]
    result = {g1: sp.cancel(scale**2 * edge), lam: sp.cancel(potential),
              xs["b"]: sp.S.One, xs["be"]: sp.cancel(beta), xs["g"]: sp.S.One}
    assert set(pairs) == set(bracket_table)
    for (x, y), val in pairs.items():
        assert sp.cancel((edge * xs[x] * xs[y] * bracket_table[x, y]).subs(result) - val) == 0
    for x, row in letters.items():
        assert set(row) == set(tree[x])
        for (y, z), val in row.items():
            pred = scale * xs[x] / (xs[y] * xs[z]) * val
            assert sp.cancel(pred.subs(result) - tree[x][y, z]) == 0
    return result, sp.cancel(scale**3 * edge**2)
