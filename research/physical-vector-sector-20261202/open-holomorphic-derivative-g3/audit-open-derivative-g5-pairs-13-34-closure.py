#!/usr/bin/env python3
"""Check all genuine-transfer master coefficients before and after pairs 13/34."""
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
    for k in ('before','pair13','pair34','after','support','out'):p.add_argument(k,type=Path)
    a=p.parse_args()
    inputs={k:getattr(a,k).read_bytes() for k in ('before','pair13','pair34','after','support')}
    old,x13,x34,new,support=map(json.loads,inputs.values())
    pp=x13['packets']+x34['packets']
    assert {(x['pair'],x['family'],x['routed_checks']) for x in pp}=={
        ('13','gluino-pair',24),('13','vector-antifield',38),('34','gluino-pair',6),('34','vector-antifield',38)}
    assert all(r[k]=='0' for r in pp for k in ('literal_pole','literal_explicit_hat_finite'))
    assert all(new[k]==old[k] for k in ('literal_pole','literal_explicit_hat_finite'))
    census=T.census(T.PRIMARY)['scalar_labels']
    result={}
    for typ,n,counts in (('box',4,(33,21,12)),('triangle',3,(13,6,7))):
        select=lambda x:x['signed_exact_mu2_1_including_hat'][typ+'_coefficients']
        rows=[select(s) for s in [old,*pp,new]]
        true=set(census[n]['true_only'])
        b=rows[0].keys()&true
        q=rows[-1].keys()&true
        assert not q-b
        assert (len(b),len(b-q),len(q))==counts
        cover={k for combinations,ks in support[typ].items() if '24' in combinations.split('_') for k in ks}
        assert q<=cover
        witnesses={}
        for k in sorted(set().union(*(r.keys() for r in rows))&true):
            z=[-S.sympify(r.get(k,'0'))/4 for r in rows]
            assert S.expand(sum(z[:-1])-z[-1])==0,(typ,k)
            if k in b:
                witnesses[k]=[str(v) for v in z]
        result[typ]={'before':len(b),'canceled':len(b-q),'after':len(q),'remaining_have_24_support':True,
                     'remaining_labels':sorted(q),'literal_witnesses':witnesses}
    a.out.write_text(json.dumps({
        'columns':['prior','13 gluino','13 vector antifield','34 gluino','34 vector antifield','residual'],
        'input_sha256':{k:sha256(v).hexdigest() for k,v in inputs.items()},
        'literal_partial_finite':new['literal_total_mu2_1'][-1][1],
        'masters':result},indent=2)+'\n')
    print({k:(v['before'],v['canceled'],v['after']) for k,v in result.items()},flush=True)
if __name__=='__main__':main()
