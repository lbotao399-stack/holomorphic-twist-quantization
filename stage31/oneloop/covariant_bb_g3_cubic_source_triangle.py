#!/usr/bin/env python3
"""Unsplit physical heat-kernel bb triangles with a cubic covariant source."""
import json
import os
from functools import lru_cache
from itertools import product

os.environ["PHYSICAL_BV_THREE_EXTERNAL_MOMENTA"] = "1"

import sympy as sp
import ol_engine as E
from covariant_bb_g2_bubble import source, trace3
from step13_s0ct import SModes

Exact, MC = E.Exact, E.MC
COLORS = tuple(product(range(2), repeat=2))
EXT_COLORS = ((0, 1), (1, 0), (0, 0))
P = ('p1', 'p2', 'p3')


class ThreeModes(SModes):
    """Include an independent source-spectator momentum, without touching g."""
    def __init__(self):
        super().__init__({
            'k1': (1,0,0), 'k2': (1,-1,0), 'k3': (1,-1,-1),
            'p1': (0,1,0), 'p2': (0,0,1), 'p3': (0,0,0),
        })
        assert len(E.BASE) == 20 and str(E.BASE[12]) == 'g'
        self.mom['p3'] = tuple(E.Poly.var(j) for j in range(16,20))
        self.momS['p3'] = tuple(E.BASE[16:20])
        self.mom['-p3'] = tuple(-x for x in self.mom['p3'])
        self.momS['-p3'] = tuple(-x for x in self.momS['p3'])


def coefficients(md, polynomial):
    return {tuple(r['fields']): sp.sympify(r['coefficient']) for r in E.show(md,polynomial)}


def compare(a,b):
    assert all(sp.expand(a.get(k,0)-b.get(k,0)) == 0 for k in a.keys()|b.keys())


def run(cubic=False):
    md=ThreeModes()
    S=md.S
    for mode,color in zip(P,EXT_COLORS):
        md.set_colour(mode,color)
    edges={j:E.edge_space(md,[f'k{j}',f'-k{j}']) for j in (1,2,3)}
    dg={j:E.gf_derivation(md,f'k{j}','G0') for j in edges}

    @lru_cache(None)
    def vertex(n, a, b):
        md.set_colour(f'k{n}',a)
        md.set_colour(f'k{n+1}',b)
        modes=(f'-k{n}',f'k{n+1}',f'p{n}')
        x,y,z=(md.colour[m] for m in modes)
        if trace3(x,y,z)==trace3(y,x,z):
            return {}
        return E.vertex(md,modes,('pure_gauge',))

    def o2():
        l=S.mul(md.letter('b','k1',''),md.letter('b','-k3',''))
        return S.scale(2,l)

    numerators={k:{} for k in ('T_un','T_cut1','T_cut2','T_cut3')}
    external=P if cubic else P[:2]
    n_good=0
    for a,b,c in product(COLORS,repeat=3):
        if not cubic and a!=c:
            continue
        I1,I2=vertex(1,a,b),vertex(2,b,c)
        if not I1 or not I2:
            continue
        for j,col in enumerate((a,b,c),1):
            md.set_colour(f'k{j}',col)
        O=source(md,('k1','-k3','p3')) if cubic else o2()
        if not O:
            continue
        n_good+=1
        # First connect the insertion to each bulk vertex, then close the
        # remaining line. The old 2-leg calibration fixes the relative signs.
        P1=E.MK.cross_propagator(md,edges[1],dg[1],O,I1)
        C1=MC.physical_heat(md,edges[1],O,I1)
        PP=E.MK.cross_propagator(md,edges[3],dg[3],P1,I2)
        CP=E.MK.cross_propagator(md,edges[3],dg[3],C1,I2)
        PC=MC.physical_heat(md,edges[3],P1,I2)
        parts={'T_un':MC.physical_propagator(md,edges[2],dg[2],PP),
               'T_cut1':MC.physical_propagator(md,edges[2],dg[2],CP),
               'T_cut2':S.scale(-1,edges[2].laplacian(1)(PP)),
               'T_cut3':MC.physical_propagator(md,edges[2],dg[2],PC)}
        for k,v in parts.items():
            numerators[k]=S.add(numerators[k],S.scale(-1,E.keep_external(md,v,external)))
    print("internal color routings", n_good, {k:len(v) for k,v in numerators.items()},flush=True)
    t=E.Integrator([[0]*4,E.BSYM,[x+y for x,y in zip(E.BSYM,E.CSYM)]])
    if not cubic:
        historical=json.loads((E.OUT/'op_b_b_pure.json').read_text())
        for k,v in numerators.items():
            compare(coefficients(md,v),{tuple(r['fields']):sp.sympify(r['coefficient'])
                    for r in historical['numerators'][k]})
    result={'diagram': 'cubic-source/2 cubic-bulk triangle' if cubic else 'quadratic-source regression triangle',
            'external_colors': EXT_COLORS if cubic else EXT_COLORS[:2],
            'momenta': 'b and c enter the two cubic bulk vertices; r enters the source spectator if present',
            'nonzero_color_routings': n_good, 'numerators':{k:E.show(md,v) for k,v in numerators.items()}}
    if cubic:  # checkpoint before integrations
        E.dump(E.OUT/'covariant_bb_g3_cubic_source_triangle_numerators.json',result)
    result.update({k:E.show_sym(md,E.integrate_poly(S,numerators['T_un'],getattr(t,fn)))
                  for k,fn in (('ordinary_log','un_log'),('ordinary_power','un_div'),('ordinary_double_power','un_div2'))})
    summed={}
    for m in (1,2,3):
        v=numerators[f'T_cut{m}']
        for fn in ('cut_fin','cut_div'):
            vals=E.integrate_poly(S,v,lambda a:getattr(t,fn)(a,m))
            result[f'{fn}{m}']=E.show_sym(md,vals)
            if fn=='cut_fin':
                for k,s in vals.items():
                    summed[k]=sp.expand(s+summed.get(k,0))
    result['summed_cut_finite']=E.show_sym(md,summed)
    if not cubic:
        compare({tuple(r['fields']):sp.sympify(r['coefficient']) for r in result['summed_cut_finite']},
                {tuple(r['fields']):sp.sympify(r['coefficient']) for r in historical['cut_finite_triangles']})
        print('Regressed all four g^2 triangle Wick numerators and the integrated marked sum.',flush=True)
    else:
        E.dump(E.OUT/'covariant_bb_g3_cubic_source_triangle.json',result)
    print({k:len(v) for k,v in result.items() if isinstance(v,list)},flush=True)
    return result


if __name__ == '__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--control-only',action='store_true')
    parser.add_argument('--cubic-only',action='store_true')
    a=parser.parse_args()
    if not a.cubic_only:
        run(False)
    if not a.control_only:
        run(True)
