#!/usr/bin/env python3
"""Audit genuinely full-transfer masters and distinguish the norm alias."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
T=SourceFileLoader('transfer',str(H/'check-open-derivative-g5-transfer-master-labels.py')).load_module()

def main():
    p=ArgumentParser()
    for k in ('before','paired','after','direct','out'):p.add_argument(k,type=Path)
    a=p.parse_args()
    raw={k:getattr(a,k).read_bytes() for k in ('before','paired','after','direct')}
    x,y,z,v=map(json.loads,raw.values())
    samples=y['packets']
    assert {(r['pair'],r['family'],r['routed_checks']) for r in samples}=={
        ('24','gluino-pair',28),('24','vector-antifield',34)}
    for k in ('literal_pole','literal_explicit_hat_finite'):
        assert all(r[k]=='0' for r in samples) and z[k]==x[k]
    geo=T.census(T.PRIMARY)
    assert geo['subsets_with_same_square']==[[1,3,4],[0,1,2,3,4]]
    checks=v['24']
    assert checks['completed']==checks['expected']==19
    out={}
    for n,typ,count in ((4,'box',12),(3,'triangle',7)):
        truth=set(geo['scalar_labels'][n]['true_only'])
        proper=set(geo['scalar_labels'][n]['proper_only'])
        assert not geo['scalar_labels'][n]['ambiguous']
        key=typ+'_coefficients'
        d,g,h,f=[w['signed_exact_mu2_1_including_hat'][key] for w in [x,*samples,z]]
        for m in set(d)|set(g)|set(h)|set(f):
            assert S.expand(sum(S.sympify(w.get(m,'0')) for w in (d,g,h))-S.sympify(f.get(m,'0')))==0,(typ,m)
        active=set(d)&truth
        assert len(active)==count
        assert not set(f)&truth
        assert (set(g)|set(h))&truth<=active
        for m in active:
            r=checks['master_rows'][m]
            assert r['complete'] and r['residual_literal']=='0'
            assert S.sympify(r['prior_literal'])==-S.sympify(d[m])/4
            for w,s in zip((g,h),samples):
                assert S.sympify(r['individual_literal'][s['family']])==-S.sympify(w.get(m,'0'))/4
        out[typ]={'previous_genuine_full_transfer':len(active),'after_genuine_full_transfer':0,
                  'remaining_nonzero_proper_subset_aliases':sorted(set(f)&proper),
                  'remaining_master_count_all_transfers':len(f)}
    r={'scope':'fixed SU(2) open-color relative derivative, partial ordinary Majorana BMHV Ward sum',
       'full_transfer_norm_squared':geo['square'],'proper_subset_alias':geo['subsets_with_same_square'][0],
       'masters':out,'literal_partial_finite':z['literal_total_mu2_1'][-1][1],
       'literal_partial_pole':z['literal_pole'],'literal_partial_explicit_hat_finite':z['literal_explicit_hat_finite'],
       'input_sha256':{k:sha256(v).hexdigest() for k,v in raw.items()}}
    a.out.write_text(json.dumps(r,indent=2)+'\n')
    print(r,flush=True)
if __name__=='__main__':
    main()
