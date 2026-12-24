#!/usr/bin/env python3
"""Physical standard-G0 bb: cubic bulk vertex paired with the quartic source."""
from itertools import permutations, product
from functools import lru_cache
import sympy as sp

import ol_engine as E

W = E.Exact.const(sp.Rational(1, 2))
SECTORS = ('pure_gauge',)
EXTERNAL = ('p1', 'p2', 'p3')
COLORS = ((0, 1), (1, 0), (0, 0))


@lru_cache(None)
def trace(*word):
    return int(all(a[1] == b[0] for a, b in zip(word, word[1:] + word[:1])))


def source(md, modes):
    """Coefficient of -(g^2/4) tr([V_{+ dot1},V_{+ dot2}]^2)."""
    S, mc = md.S, E.MC
    vec = {(d, m): {(md.idx[m]*mc.NP+mu,): E.Exact.const(mc.SIG[mu][0, d])
                     for mu in range(4) if mc.SIG[mu][0, d]}
           for d in range(2) for m in modes}
    out = {}
    for a, b, c, d in permutations(modes):
        x, y, z, w = (md.colour[i] for i in (a, b, c, d))
        weight = trace(x, y, z, w) - trace(y, x, z, w) - trace(x, y, w, z) + trace(y, x, w, z)
        if weight:
            v = S.mul(S.mul(vec[0, a], vec[1, b]), S.mul(vec[0, c], vec[1, d]))
            out = S.add(out, S.scale(E.Exact.const(sp.Rational(-weight, 4))*mc.GAUGE*mc.GAUGE, v))
    return out


def run():
    result = {}
    for ext in EXTERNAL:
        # Both spectators enter only the derivative-free quartic insertion.
        # Their momentum coordinates are not used and do not constrain the insertion transfer.
        md = E.GenModes(dict(k1=(1, 0, 0), k2=(1, -1, 0),
                             **{m: ((0, 1, 0) if m == ext else (0, 0, 0)) for m in EXTERNAL}))
        S = md.S
        for m, col in zip(EXTERNAL, COLORS):
            md.set_colour(m, col)
        bulk = ('-k1', 'k2', ext)
        operator = ('k1', '-k2', *(m for m in EXTERNAL if m != ext))
        un, c1, c2 = {}, {}, {}
        for a, b in product(tuple(product(range(2), repeat=2)), repeat=2):
            md.set_colour('k1', a)
            md.set_colour('k2', b)
            O = source(md, operator)
            if not O:
                continue
            B = E.vertex(md, bulk, SECTORS)
            if not B:
                continue
            un = S.add(un, S.scale(-W, E.keep_external(md, E.propagate(md, 'k1', 'G0',
                       E.propagate(md, 'k2', 'G0', S.mul(B, O))), EXTERNAL)))
            c1 = S.add(c1, S.scale(W, E.keep_external(md, E.propagate(md, 'k2', 'G0',
                       E.cut(md, 'k1', B, O)), EXTERNAL)))
            c2 = S.add(c2, S.scale(W, E.keep_external(md, E.propagate(md, 'k1', 'G0',
                       E.cut(md, 'k2', B, O)), EXTERNAL)))
        t = E.Integrator([[0, 0, 0, 0], E.BSYM])
        row = { 'ordinary_numerator': E.show(md, un),
                'ordinary_log': E.show_sym(md, E.integrate_poly(S, un, t.un_log)),
                'ordinary_power': E.show_sym(md, E.integrate_poly(S, un, t.un_div)),
                'first_mark_numerator': E.show(md, c1), 'second_mark_numerator': E.show(md, c2),
                'first_mark_finite': E.show_sym(md, E.integrate_poly(S,c1,lambda x:t.cut_fin(x,1))),
                'second_mark_finite': E.show_sym(md, E.integrate_poly(S,c2,lambda x:t.cut_fin(x,2))),
                'first_mark_power': E.show_sym(md, E.integrate_poly(S,c1,lambda x:t.cut_div(x,1))),
                'second_mark_power': E.show_sym(md, E.integrate_poly(S,c2,lambda x:t.cut_div(x,2))) }
        result[ext] = row
        print(ext, {k:len(v) for k,v in row.items()}, flush=True)
    return result


if __name__ == '__main__':
    E.dump(E.OUT/'covariant_bb_g3_quartic_source.json', {
        'source': '-(g^2/4) tr([V_{+ dot1},V_{+ dot2}]^2)',
        'scheme': 'physical unsplit standard G0, historical +trace source; units 1/(16 pi^2)',
        'external_colors_in_order': COLORS,
        'momentum': 'b components always denote the unrestricted momentum at the cubic bulk vertex',
        'per_bulk_attachment': run(),
    })
