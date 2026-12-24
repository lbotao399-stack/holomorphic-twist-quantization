#!/usr/bin/env python3
"""Numeric and exact master checks for the quartic exterior sewings only."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from itertools import combinations
from math import fsum
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
C=load('combine-open-derivative-g5-ordinary-vector')
F=load('combine-open-derivative-g5-gluino-pair-and-previous-linear')
Q=load('check-open-derivative-g5-ordinary-vector-pentagon-parameter')

def evaluate(x,reps,n):
    v0=complex(x.subs(dict.fromkeys(x.free_symbols,0)))
    vs=[v0,*[complex(x.coeff(k))*Q.scalar(tuple(map(tuple,reps[k.name])),n)
             for k in sorted(x.free_symbols,key=str)]]
    return -complex(fsum(v.real for v in vs),fsum(v.imag for v in vs))/4
def main():
    ap=ArgumentParser()
    for f in ('input','existing','dest'):ap.add_argument(f,type=Path)
    args=ap.parse_args()
    q=json.loads(args.input.read_text())
    p=json.loads(args.existing.read_text())
    assert [r['pair'] for r in q['rows']]==['124','134']
    assert all([r['total'][0],r['total'][2]]==['0','0'] for r in q['rows'])
    expr={}
    reps={}
    for r in q['rows']:
        expr[r['pair']]=S.sympify(r['total'][1])
        for route,*_ in r['routes']:
            seq=tuple(sorted(set(map(tuple,route))))
            for m in (3,4):
                for rr in combinations(seq,m):
                    reps[C.scalar_label(rr)]=rr
    subtotal=S.expand(sum(expr.values()))
    assert subtotal==S.sympify(q['total'][1])
    by={}
    for k,x in list(expr.items())+[('complete_quartic_exterior',subtotal)]:
        vals=[[n,str(evaluate(x,reps,n))] for n in (18,24,30)]
        assert abs(complex(vals[-1][1])-complex(vals[-2][1]))<1e-8
        by[k]={'literal_finite':vals,**F.export(x,reps)}
    x,r=F.decode(p['sum_of_four'])
    whole=S.expand(x+subtotal)
    lost={z.name for z in (x.free_symbols|subtotal.free_symbols)-whole.free_symbols}
    new={'tracked_triangle_and_box_labels_that_vanish':sorted(lost),
         'surviving_box':sum(k.name.startswith('box_') for k in whole.free_symbols),
         'surviving_triangle':sum(k.name.startswith('triangle_') for k in whole.free_symbols)}
    out={'original_pole':'0','explicit_hatted_finite':'0','by_exterior_sewing':by,
         'adding_to_four_old_linear_families':new}
    args.dest.write_text(json.dumps(out,indent=2)+'\n')
    print({k:x['literal_finite'][-1] for k,x in by.items()},new,flush=True)
if __name__=='__main__':main()
