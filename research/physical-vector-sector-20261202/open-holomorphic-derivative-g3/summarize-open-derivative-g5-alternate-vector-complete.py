#!/usr/bin/env python3
"""Assemble exact incoming pure-vector amplitudes in the common scalar basis."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
N=SourceFileLoader('vector_lower_numerics',str(H/'summarize-open-derivative-g5-nonlinear-triples.py')).load_module()

def main():
    p=ArgumentParser(description=__doc__)
    for n in ('lower','highest','out'):p.add_argument(n,type=Path)
    a=p.parse_args()
    raws=[a.lower.read_bytes(),a.highest.read_bytes()]
    d,upper=map(json.loads,raws)
    assert sorted(map(int,d['topologies']))==[2,3,4,5] and list(upper['topologies'])==['6']
    t=d['topologies']|upper['topologies']
    q=lambda s:S.expand(sum(S.sympify(x[s]) for x in t.values()))
    pole,hat,bar=map(q,('pole','explicit_hat_finite','barred_finite'))
    mu=S.Symbol('log_mu2')
    assert bar.coeff(mu)==pole and (pole,hat)==(S.Integer(56),S.Rational(293,20))
    reps={}
    for v in t.values():
        for k,r in v['scalar_masters'].items():
            reps[k]=tuple(map(tuple,r))
    complete=S.expand(bar.subs(mu,0)+hat)
    f=N.F.export(complete,reps)
    vals=[[n,str(N.evaluate(complete,reps,n))] for n in (20,26,32)]
    assert abs(complex(vals[-1][1])-complex(vals[-2][1]))<1e-8
    out=dict(scope='Alternate-color incoming pure-vector cycles with two to six internal lines only.',
        physical_colors=[2,3,1,1,1,2,2],source_sha256=[sha256(raw).hexdigest() for raw in raws],
        total_routes=sum(x['routes'] for x in t.values()),raw_orientation_checks=d['raw_orientation_checks']+upper['raw_orientation_checks'],
        regular_box_route_cut_checks=sum(x['regular_box_cut_checks'] for x in t.values()),
        literal_pole=str(-pole/4),literal_explicit_hat_finite=str(-hat/4),
        literal_finite_mu2_1=vals,
        surviving_masters=Counter(x.name.split('_')[0] for x in complete.free_symbols),
        signed_exact_mu2_1_including_hat=f)
    a.out.write_text(json.dumps(out,indent=1)+'\n')
    print(out['total_routes'],out['surviving_masters'],out['literal_pole'],out['literal_explicit_hat_finite'],vals,flush=True)
if __name__=='__main__':
    main()
