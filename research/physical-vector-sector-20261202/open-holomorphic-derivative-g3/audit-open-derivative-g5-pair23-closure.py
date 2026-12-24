#!/usr/bin/env python3
"""Verify exact pure-transfer cancellations when the 23 pair is added."""
import argparse
import hashlib
import json
from pathlib import Path
import sympy as S

def main():
    p=argparse.ArgumentParser()
    for k in ('before','packets','after','pair_support','output'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    inputs={k:getattr(a,k).read_bytes() for k in ('before','packets','after','pair_support')}
    old,pair,new,support=map(json.loads,inputs.values())
    assert {(r['pair'],r['family'],r['routed_checks']) for r in pair['packets']}=={
        ('23','gluino-pair',24),('23','vector-antifield',40)}
    assert all(r[k]=='0' for r in pair['packets']
               for k in ('literal_pole','literal_explicit_hat_finite'))
    assert all(new[k]==old[k] for k in ('literal_pole','literal_explicit_hat_finite'))
    extract=lambda x,k:x['signed_exact_mu2_1_including_hat'][k+'_coefficients']
    result={}
    for kind,exclusive_count,lost_count in [('box',8,9),('triangle',1,1)]:
        b,d=extract(old,kind),extract(new,kind)
        g,v=(extract(r,kind) for r in pair['packets'])
        def at(m,k):return S.sympify(m.get(k,'0'))
        for k in b.keys()|g.keys()|v.keys()|d.keys():
            assert S.expand(at(b,k)+at(g,k)+at(v,k)-at(d,k))==0,(kind,k)
        canceled=b.keys()-d.keys()
        assert len(canceled)==lost_count and not d.keys()-b.keys()
        exclusive={k for k,r in support[kind]['master_routes'].items()
                   if r['capable_pairs']==['23']}
        assert len(exclusive)==exclusive_count and exclusive<=canceled
        # Exact exported coefficients use curvature normalization.
        # Convert every contribution to the literal relative b operator here.
        result[kind]={'prior':len(b),'after':len(d),'only_pair_23':sorted(exclusive),
                      'canceled_literal_coefficients':{
                        k:[str(-at(m,k)/4) for m in (b,g,v,d)]
                        for k in sorted(canceled)}}
    a.output.write_text(json.dumps({
        'basis':'literal relative b operator; columns prior, gluino pair, vector antifield, residual',
        'source_sha256':{k:hashlib.sha256(v).hexdigest() for k,v in inputs.items()},
        'masters':result,'partial_literal_finite':new['literal_total_mu2_1'][-1][1],
        'literal_pole':new['literal_pole'],'literal_explicit_hat_finite':new['literal_explicit_hat_finite']
    },indent=2)+'\n')

if __name__=='__main__':
    main()
