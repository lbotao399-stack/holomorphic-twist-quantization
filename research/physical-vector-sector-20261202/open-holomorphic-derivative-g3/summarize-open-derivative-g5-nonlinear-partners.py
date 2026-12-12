#!/usr/bin/env python3
"""Literal Laurent coefficients for evaluated nonlinear exterior packets."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from itertools import combinations
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
C=load('combine-open-derivative-g5-ordinary-vector')
F=load('combine-open-derivative-g5-gluino-pair-and-previous-linear')
Q=load('summarize-open-derivative-g5-nonlinear-triples')
def main():
    a=ArgumentParser()
    a.add_argument('output',type=Path)
    a.add_argument('inputs',type=Path,nargs='+')
    p=a.parse_args()
    rows=[r for path in p.inputs for r in json.loads(path.read_text())]
    keys=[(r['pair'],r['family'],tuple(r['colors'])) for r in rows]
    assert len(set(keys))==len(rows)
    reps={}
    for r in rows:
        for route,*_ in r['routes']:
            seq=tuple(sorted(set(map(tuple,route))))
            for m in (3,4):
                for rr in combinations(seq,m):reps[C.scalar_label(rr)]=rr
    def extract(v):
        pole,bar,hat=map(S.sympify,v)
        assert S.expand(bar.coeff(C.MU)-pole)==0
        expr=S.expand(bar.subs(C.MU,0)+hat)
        numbers=[[n,str(Q.evaluate(expr,reps,n))] for n in (18,24,30)]
        assert abs(complex(numbers[-1][1])-complex(numbers[-2][1]))<1e-8
        return {'literal_pole':str(-pole/4),'literal_explicit_hat_finite':str(-hat/4),
                'literal_finite_at_mu2_1':numbers,'signed_barred_finite_with_scale':str(bar),
                'signed_exact_mu2_1_including_hat':F.export(expr,reps)}
    vals=[extract(r['total']) for r in rows]
    summed=[S.expand(sum(S.sympify(r['total'][i]) for r in rows)) for i in range(3)]
    combo=extract(summed)
    ans={'packets':[dict(pair=r['pair'],family=r['family'],colors=r['colors'],
                         routed_checks=r['checks'],**v) for r,v in zip(rows,vals)],
         'total':combo}
    p.output.write_text(json.dumps(ans,indent=2)+'\n')
    print([(r['pair'],v['literal_pole'],v['literal_finite_at_mu2_1'][-1]) for r,v in zip(rows,vals)],flush=True)
    print(combo['literal_pole'],combo['literal_explicit_hat_finite'],combo['literal_finite_at_mu2_1'][-1],flush=True)
if __name__=='__main__':main()
