#!/usr/bin/env python3
"""Physical standard-G0 bb: cubic source paired with the quartic bulk vertex."""
from itertools import permutations, product

import sympy as sp
import ol_engine as E
from covariant_bb_g2_bubble import source
from covariant_bb_g3_quartic_source import trace, EXTERNAL, COLORS
from step13_s0ct import SModes

W = E.Exact.const(sp.Rational(1, 2))
COLORS_INTERNAL = tuple(product(range(2), repeat=2))


def quartic_expanded(md, modes):
    """Direct labeled coefficient of -(g^2/4) sum_{mu,nu} tr([V_mu,V_nu]^2)."""
    S = md.S
    has = {}
    for a, b, c, d in permutations(modes):
        x, y, z, w = (md.colour[i] for i in (a, b, c, d))
        weight = trace(x, y, z, w) - trace(y, x, z, w) - trace(x, y, w, z) + trace(y, x, w, z)
        if weight:
            for mu, nu in product(range(4), repeat=2):
                m = tuple(sorted(md.gen(f'V{axis}', slot)
                                 for slot, axis in zip((a, b, c, d), (mu, nu, mu, nu))))
                has[m] = has.get(m, 0) + weight
    return {m: E.Exact.const(sp.Rational(-w, 4))*E.MC.GAUGE*E.MC.GAUGE
            for m,w in has.items() if w}


def run():
    result = {}
    quartic_audits = 0
    for spectator in EXTERNAL:
        pair = [p for p in EXTERNAL if p != spectator]
        # b is bulk-pair total; c is the source spectator momentum. The quartic
        # has no derivatives, so the individual split of b never enters it.
        md = SModes(dict(k1=(1, 0, 0), k2=(1, -1, 0),
                        **{spectator: (0, 0, 1), pair[0]: (0, 1, 0), pair[1]: (0, 0, 0)}))
        S = md.S
        for m, color in zip(EXTERNAL, COLORS):
            md.set_colour(m, color)
        opm = (spectator, 'k1', '-k2')
        bm = ('-k1', 'k2', *pair)
        edge = {e:E.edge_space(md, [e, md.negof[e]]) for e in ('k1', 'k2')}
        dg = {e:E.gf_derivation(md, e, 'G0') for e in edge}
        def propagate(e, P):
            return S.scale(-1, E.MC.physical_propagator(md, edge[e], dg[e], P))
        un, cuts = {}, [{}, {}]
        for a, b in product(COLORS_INTERNAL, repeat=2):
            md.set_colour('k1', a)
            md.set_colour('k2', b)
            B = quartic_expanded(md,bm)
            O = source(md,opm)
            if not B or not O:
                continue
            if quartic_audits < 3:
                assert B == E.quartic(md, bm, ('pure_gauge',))
                quartic_audits += 1
            un = S.add(un, S.scale(-W,E.keep_external(md,
                       propagate('k1',propagate('k2',S.mul(B,O))), EXTERNAL)))
            for j,(e,f) in enumerate((('k1','k2'),('k2','k1'))):
                cut = E.cut(md,e,B,O)
                assert not cut  # source has no vector antifield; bulk vertex is all vectors
                cuts[j] = S.add(cuts[j],S.scale(W,E.keep_external(md,propagate(f,cut),EXTERNAL)))
        t = E.Integrator([[0,0,0,0],E.BSYM])
        lg = E.integrate_poly(S,un,t.un_log)
        pow1 = E.integrate_poly(S,un,t.un_div)
        for m,coef in un.items():
            C = coef.sym()
            assert sp.Poly(C,*E.QSYM,*E.BSYM,*E.CSYM).total_degree() <= 1
            assert sp.expand(C.subs(dict(zip(E.QSYM,(b/2 for b in E.BSYM))),simultaneous=True)
                             - lg.get(m,0)) == 0
        assert not pow1 and not any(cuts)
        row = {'ordinary_numerator': E.show(md,un), 'ordinary_log': E.show_sym(md,lg),
               'ordinary_power': E.show_sym(md,pow1),
               'first_mark_numerator': E.show(md,cuts[0]), 'second_mark_numerator': E.show(md,cuts[1])}
        result[spectator] = row
        print(spectator, {k:len(v) for k,v in row.items()}, flush=True)
    assert quartic_audits == 3
    return {'engine_quartic_cross_checks': quartic_audits, 'per_source_spectator': result}


if __name__ == '__main__':
    E.dump(E.OUT/'covariant_bb_g3_cubic_source_quartic_bulk.json', {
        'source': 'i g tr([V_{+ dot1},V_{+ dot2}] fhat_linear)',
        'bulk': '-(g^2/4) sum_{mu,nu} tr([V_mu,V_nu]^2)',
        'scheme': 'physical unsplit standard G0, historical +trace source; units 1/(16 pi^2)',
        'external_colors_in_order': COLORS,
        'momentum': 'b is the total exterior bulk-pair momentum, c the unrestricted source spectator momentum',
        **run(),
    })
