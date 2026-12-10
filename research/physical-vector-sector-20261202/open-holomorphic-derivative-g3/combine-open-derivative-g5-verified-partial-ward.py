#!/usr/bin/env python3
"""Overlap-safe partial order-five Ward sum, with separate poles and hatted terms."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
F=load('combine-open-derivative-g5-gluino-pair-and-previous-linear')
Q=load('summarize-open-derivative-g5-nonlinear-triples')
def main():
    a=ArgumentParser()
    for n in ('linear','triangles','boxes','quartic','quadratic','dest'):a.add_argument(n,type=Path)
    p=a.parse_args()
    d=[json.loads(f.read_text()) for f in (p.linear,p.triangles,p.boxes,p.quartic,p.quadratic)]
    base,tri,box,quartic,quad=d
    r=base['sum_of_four']
    t=tri['signed_exact_combined']
    b=box['signed_exact_combined']
    c=quartic['by_exterior_sewing']['complete_quartic_exterior']
    q=quad['total']
    names=('four_linear_families','ordinary_gaugino_antifield_triangles','ordinary_gaugino_antifield_boxes',
           'quartic_nonlinear_exterior','quadratic_explicit_minus_insertion')
    seq=(r,t,b,c,q['signed_exact_mu2_1_including_hat'])
    reps={}
    total=S.S.Zero
    history={}
    for name,item in zip(names,seq):
        e,rs=F.decode(item)
        reps.update(rs)
        w=S.expand(total+e)
        history[name]={'canceled_master_labels':sorted(i.name for i in (total.free_symbols|e.free_symbols)-w.free_symbols),
                       'nonzero_box':sum(i.name.startswith('box_') for i in w.free_symbols),
                       'nonzero_triangle':sum(i.name.startswith('triangle_') for i in w.free_symbols)}
        total=w
    pole=sum(S.sympify(x['signed_pole']) for x in (r,t,b))-4*S.sympify(q['literal_pole'])
    hat=sum(S.sympify(x['signed_explicit_hat_finite']) for x in (r,t,b))-4*S.sympify(q['literal_explicit_hat_finite'])
    assert S.expand(-pole/4)==S.Rational(1,3)-45*S.I/32
    assert S.expand(-hat/4)==-S.Rational(167,480)-S.I
    num=[[n,str(Q.evaluate(total,reps,n))] for n in (23,29)]
    assert abs(complex(num[-1][1])-complex(num[-2][1]))<1e-7
    out={'included':names,'literal_pole':str(S.expand(-pole/4)),'literal_explicit_hat_finite':str(S.expand(-hat/4)),
         'literal_finite_at_mu2_1':num,'master_support_history':history,
         'signed_exact_mu2_1_including_hat':F.export(total,reps)}
    p.dest.write_text(json.dumps(out,separators=(',',':'))+'\n')
    print(out['literal_pole'],out['literal_explicit_hat_finite'],num,history,flush=True)

if __name__=='__main__':main()
