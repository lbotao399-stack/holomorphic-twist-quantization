#!/usr/bin/env python3
"""Exact routing reflection check for the cubic-source physical triangle."""
from pathlib import Path
import gzip
import json

import sympy as sp

ODD = {'lambda_+', 'lambda_-', 'bar_lambda_dot+', 'bar_lambda_dot-', 'c', 'cprime'}
Q, B, C = (sp.symbols(prefix+'0:4') for prefix in 'qbc')


def odd(field):
    field = field.split('(')[0]
    return (field.removesuffix('^ddagger') in ODD) != field.endswith('^ddagger')


def exchange(row, integrate=False):
    fields = row['fields']
    assert len(fields)==3 and all(f.endswith(f'(p{i})') for i,f in enumerate(fields,1))
    out = (fields[1][:-4]+'(p1)', fields[0][:-4]+'(p2)', fields[2])
    # Slot exchange on graded fields, and sign of the invariant color trilinear
    # tr(A[B,C]) upon swapping the two noncentral bulk packets.
    sign = 1 if odd(fields[0]) and odd(fields[1]) else -1
    swap=dict(zip(B+C,C+B))
    if not integrate:
        swap.update(zip(Q,(b+c-q for b,c,q in zip(B,C,Q))))
    return out, sp.expand(sign*sp.sympify(row['coefficient']).xreplace(swap))


def verify(A,B, integrated=False):
    target={tuple(r['fields']):sp.sympify(r['coefficient']) for r in B}
    for row in A:
        fields,coef=exchange(row,integrated)
        assert sp.expand(coef-target.pop(fields,0))==0,fields
    assert not target
    return len(A)


def main():
    path=Path(__file__).parent/'out'
    stem='covariant_bb_g3_cubic_source_triangle'
    plain=path/(stem+'.json')
    packed=path/(stem+'.json.gz')
    raw=path/(stem+'_numerators.json')
    if plain.exists():
        integrated=json.loads(plain.read_text())
    elif packed.exists():
        integrated=json.loads(gzip.decompress(packed.read_bytes()))
    else:
        integrated=None
    data=integrated if integrated is not None else json.loads(raw.read_text())
    nums=data['numerators']
    checks=sum(verify(nums[a],nums[b])
               for a,b in (('T_un','T_un'),('T_cut1','T_cut3'),('T_cut2','T_cut2')))
    print('Reflected Wick numerators:',checks,flush=True)
    if integrated is not None:
        d=integrated
        rows=(('ordinary_log','ordinary_log'),('ordinary_power','ordinary_power'),
              ('ordinary_double_power','ordinary_double_power'),
              ('cut_fin1','cut_fin3'),('cut_fin2','cut_fin2'),
              ('cut_div1','cut_div3'),('cut_div2','cut_div2'))
        print('Reflected integrated coefficients:',sum(verify(d[a],d[b],True) for a,b in rows))
        # At most one Wick pair is possible in a numerator of degree <=3
        # in q. Its coefficient is (1/4) Delta_q evaluated at the Gaussian
        # mean. The simplex volume is 1/2 and the mean is affine in its
        # parameters, so only the centroid (2b+c)/3 is needed.
        centroid=dict(zip(Q,((2*b+c)/3 for b,c in zip(B,C))))
        actual={tuple(row['fields']):sp.sympify(row['coefficient']) for row in d['ordinary_log']}
        for row in nums['T_un']:
            v=sp.sympify(row['coefficient'])
            assert sp.Poly(v,*Q).total_degree() <= 3
            lap=sum(sp.diff(v,q,2) for q in Q)
            predicted=sp.expand(lap.xreplace(centroid)/8)
            assert sp.expand(predicted-actual.pop(tuple(row['fields']),0))==0
        assert not actual and not d['ordinary_power'] and not d['ordinary_double_power']
        print('Centroid UV log replay:',len(nums['T_un']))


if __name__ == '__main__':
    main()
