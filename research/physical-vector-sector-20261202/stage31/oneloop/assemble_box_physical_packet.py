#!/usr/bin/env python3
"""Sum bare marked g^3 families on one physical V/bar-gaugino/V packet."""
import json
import sympy as sp
from covariant_bb_g3_quadratic_source_box import B,C,R,E,relabel

TARGET=('V1(p1)','bar_lambda_dot-(p2)','V0(p3)')
NAMES=tuple(f[:-4] for f in TARGET)


def read(stem):
    return json.loads((E.OUT/(stem+'.json')).read_text())


def box_packet(order):
    packet='_'.join(NAMES[j] for j in order)
    return read('covariant_bb_g3_quadratic_source_box_'+packet+'_integrated')


def sum_rows(rows,order):
    return relabel(rows,order).get(TARGET,0)


def run():
    # One orientation of each of the three unoriented cubic orders.
    box_orders=((0,1,2),(0,2,1),(1,0,2))
    box={}
    for order in box_orders:
        d=box_packet(order)
        assert not d['ordinary'] and not any(d['marked']['power'].values())
        box[str(order)]=sp.expand(sum(sum_rows(rows,order) for rows in d['marked']['finite'].values()))
    c3=read('covariant_bb_g3_cubic_source_triangle')
    assert not any(c3[f'cut_div{j}'] for j in (1,2,3))
    spectators=((0,1,2),(0,2,1),(1,2,0))
    tri3={str(order):sum_rows(c3['summed_cut_finite'],order) for order in spectators}
    c2=read('covariant_bb_g3_quadratic_source_triangle')['forward']
    assert not any(c2[f'cut_div{j}'] for j in (1,2,3))
    # The only possibly contributing cubic exterior is the barred gaugino:
    # the two exterior quartic slots are both vectors. In the stored triangle
    # b is the cubic transfer, and c is the SUM of vectors, not one vector.
    start=('bar_lambda_dot-(p1)','V1(p2)','V0(p3)')
    row=next(row for row in c2['summed_cut_finite'] if tuple(row['fields'])==start)
    replace={**dict(zip(B,C)),**dict(zip(C,(a+b for a,b in zip(B,R))))}
    tri2=sp.expand(-sp.sympify(row['coefficient']).xreplace(replace))
    # Both bubble families have identically zero marked coefficients.
    total=sp.expand(sum(box.values())+sum(tri3.values())+tri2)
    res={'fields':TARGET,'box_orders':box,'cubic_source_triangle':tri3,'quadratic_source_triangle':tri2,
         'bare_marked_sum':total,'prescription':'one orientation per unlabeled cycle; before source, outgoing, bulk Ward terms'}
    E.dump(E.OUT/'physical_bb_g3_V1_gaugino_V0_marked_sum.json',res)
    print(json.dumps(res,default=str,indent=1))

if __name__=='__main__':
    run()
