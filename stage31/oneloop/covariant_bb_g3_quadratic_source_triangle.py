#!/usr/bin/env python3
"""Physical standard-gauge quadratic bb source, cubic and quartic bulk vertices."""
from itertools import product
import json
import sys
import sympy as sp

from covariant_bb_g3_cubic_source_triangle import E, MC, COLORS, EXT_COLORS, coefficients, compare
from covariant_bb_g3_cubic_source_quartic_bulk import quartic_expanded
from step13_s0ct import SModes
from covariant_bb_g2_bubble import trace3

EXTERNAL=('p1','p2','p3')


def run(reverse=False):
    shift1=E.CSYM if reverse else E.BSYM
    mid=(1,0,-1) if reverse else (1,-1,0)
    md=SModes({'k1':(1,0,0),'k2':mid,'k3':(1,-1,-1),
               'p1':(0,1,0),'p2':(0,0,1),'p3':(0,0,0)})
    for m,col in zip(EXTERNAL,EXT_COLORS):
        md.set_colour(m,col)
    S=md.S
    line={j:E.edge_space(md,[f'k{j}',f'-k{j}']) for j in (1,2,3)}
    dg={j:E.gf_derivation(md,f'k{j}','G0') for j in line}
    local_source=S.scale(2,S.mul(md.letter('b','k1',''),md.letter('b','-k3','')))
    numerators={k:{} for k in ['ordinary','mark1','mark2','mark3']}
    n=0
    prefix='covariant_bb_g3_quadratic_source_triangle'
    label='reverse' if reverse else 'forward'
    checkpoint=E.OUT/f'{prefix}_{label}_numerators.json'
    if '--resume' in sys.argv and checkpoint.exists():
        frozen=json.loads(checkpoint.read_text())
        assert frozen['reverse']==reverse
        n=frozen['number_of_color_routings']
        def make_row(row):
            slots=[]
            for field in row['fields']:
                name,mode=field[:-1].split('(')
                slots.append(md.gen(name,mode))
            return tuple(slots),E.Exact.const(sp.sympify(row['coefficient']))
        numerators={k:dict(make_row(row) for row in vals) for k,vals in frozen['numerators'].items()}
    else:
        for a,b in product(COLORS,repeat=2):
            for j,col in enumerate((a,b,a),1):
                md.set_colour(f'k{j}',col)
            cub=('-k2','k3','p1') if reverse else ('-k1','k2','p1')
            qua=('-k1','k2','p2','p3') if reverse else ('-k2','k3','p2','p3')
            x,y,z=(md.colour[m] for m in cub)
            if trace3(x,y,z)==trace3(y,x,z):
                continue
            Q=quartic_expanded(md,qua)
            if not Q:
                continue
            V=E.vertex(md,cub,('pure_gauge',))
            n+=1
            first,last=(Q,V) if reverse else (V,Q)
            O=local_source
            D=lambda j,F,G:E.MK.cross_propagator(md,line[j],dg[j],F,G)
            C=lambda j,F,G:MC.physical_heat(md,line[j],F,G)
            U=D(1,O,first)
            UU=D(3,U,last)
            K1=C(1,O,first)
            if not reverse:
                assert not C(3,O,last)
            else:
                assert not K1
            parts={'ordinary':MC.physical_propagator(md,line[2],dg[2],UU),
                   'mark1':MC.physical_propagator(md,line[2],dg[2],D(3,K1,last)),
                   'mark2':S.scale(-1,line[2].laplacian(1)(UU)),
                   'mark3':MC.physical_propagator(md,line[2],dg[2],C(3,U,last))}
            for k,v in parts.items():
                numerators[k]=S.add(numerators[k],S.scale(-1,E.keep_external(md,v,EXTERNAL)))
    print('routings', reverse,n,{k:len(v) for k,v in numerators.items()}, flush=True)
    t=E.Integrator([[0]*4,shift1,[x+y for x,y in zip(E.BSYM,E.CSYM)]])
    result={'reverse': reverse, 'number_of_color_routings':n,
            'numerators':{k:E.show(md,v) for k,v in numerators.items()}}
    E.dump(E.OUT/f'covariant_bb_g3_quadratic_source_triangle_{"reverse" if reverse else "forward"}_numerators.json',result)
    ordinary=numerators['ordinary']
    result.update({key:E.show_sym(md,E.integrate_poly(S,ordinary,getattr(t,f)))
                   for key,f in (('ordinary_log','un_log'),('ordinary_power','un_div'),('ordinary_double_power','un_div2'))})
    for edge in (1,2,3):
        for fn in ('cut_fin','cut_div'):
            coef=E.integrate_poly(S,numerators[f'mark{edge}'],lambda x:getattr(t,fn)(x,edge))
            result[f'{fn}{edge}']=E.show_sym(md,coef)
    cut={}
    for e in (1,2,3):
        for row in result[f'cut_fin{e}']:
            k=tuple(row['fields'])
            cut[k]=sp.expand(cut.get(k,0)+sp.sympify(row['coefficient']))
    result['summed_cut_finite']=[{'fields':k,'coefficient':str(v)}
                                for k,v in sorted(cut.items()) if v]
    print({k:len(v) for k,v in result.items() if isinstance(v,list)},flush=True)
    return result


def verify(forward,reverse):
    def sym(row):
        return {tuple(r['fields']):sp.sympify(r['coefficient']) for r in row}
    flip=dict(zip(E.QSYM,(b+c-q for b,c,q in zip(E.BSYM,E.CSYM,E.QSYM))))
    mark_n=0
    for a,b in (('ordinary','ordinary'),('mark1','mark3'),('mark2','mark2'),('mark3','mark1')):
        v=sym(forward['numerators'][a])
        w=sym(reverse['numerators'][b])
        compare({k:sp.expand(x.xreplace(flip)) for k,x in v.items()},w)
        mark_n+=len(v)
    int_n=0
    for a,b in [('ordinary_log','ordinary_log'),('ordinary_power','ordinary_power'),
                ('ordinary_double_power','ordinary_double_power'),('summed_cut_finite','summed_cut_finite')]+[
                (f'{f}{a}',f'{f}{b}') for f in ('cut_fin','cut_div') for a,b in ((1,3),(2,2),(3,1))]:
        compare(sym(forward[a]),sym(reverse[b]))
        int_n+=len(forward[a])
    q=E.QSYM
    ctr=dict(zip(q,((2*b+c)/3 for b,c in zip(E.BSYM,E.CSYM))))
    target=sym(forward['ordinary_log'])
    for k,v in sym(forward['numerators']['ordinary']).items():
        assert sp.Poly(v,*q).total_degree()<=3
        u=sp.expand(sum(sp.diff(v,w,2) for w in q).xreplace(ctr)/8)
        assert sp.expand(u-target.pop(k,0))==0
    assert not target
    assert not forward['ordinary_power'] and not forward['ordinary_double_power']
    return {'routing_numerators_checked':mark_n,'routing_integrals_checked':int_n,
            'independent_centroid_log_checked':len(forward['numerators']['ordinary'])}


if __name__=='__main__':
    F,R=run(),run(True)
    checks=verify(F,R)
    E.dump(E.OUT/'covariant_bb_g3_quadratic_source_triangle.json',{
           'colors':EXT_COLORS, 'momenta':'b enters cubic vertex, c is the total entering quartic vertex',
           'operator':'tr(fhat_linear^2)', 'forward':F,'reverse':R,'checks':checks})
    print(checks,flush=True)
