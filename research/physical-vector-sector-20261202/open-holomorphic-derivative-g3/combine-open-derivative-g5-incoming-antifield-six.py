#!/usr/bin/env python3
"""Add an endpoint-free six-denominator ordinary antifield channel once."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
F=SourceFileLoader('ward_exact',str(H/'combine-open-derivative-g5-gluino-pair-and-previous-linear.py')).load_module()
T=SourceFileLoader('ward_transfer',str(H/'check-open-derivative-g5-transfer-master-labels.py')).load_module()

def main():
    p=ArgumentParser()
    for k in ('base','analytic','numeric','out','support'):p.add_argument(k,type=Path)
    p.add_argument('--channel',choices=('rigid-plus','rigid-minus'),default='rigid-plus')
    a=p.parse_args()
    d=json.loads(a.base.read_text())
    s=json.loads(a.analytic.read_text())['results'][a.channel]
    n=json.loads(a.numeric.read_text())['results'][a.channel]
    key='ordinary_linear_antifield_six_'+a.channel.replace('-','_')
    assert key not in d['included'] and 'ordinary_linear_antifield_power_zero_five' in d['included']
    # The six-factor packet is disjoint by original denominator count, even
    # though an affine identity rewrites it as a sum of five-factor integrals.
    assert all(S.sympify(s[k])==0 for k in ('signed_pole','signed_explicit_hat_finite'))
    base,gm=F.decode(d['signed_exact_mu2_1_including_hat'])
    z,gn=F.decode(s)
    e=S.expand(base+z)
    d['signed_exact_mu2_1_including_hat']=F.export(e,{**gm,**gn})
    d['included'].append(key)
    x=d['literal_total_mu2_1'][-1]
    y=n[-1]
    d['literal_total_mu2_1']=[[ [x[0],y['order']],str(complex(x[1])+complex(y['literal_finite'])) ]]
    d['scope']+='; includes the endpoint-free six-denominator '+a.channel+' channel'
    for f in (a.analytic,a.numeric):d['source_sha256'][f.name]=sha256(f.read_bytes()).hexdigest()
    labels=T.census(T.PRIMARY)['scalar_labels']
    receipt={}
    for k,N in [('box',4),('triangle',3)]:
        only=set(labels[N]['true_only'])
        bb={q.name for q in base.free_symbols}&only
        cc={q.name for q in z.free_symbols}&only
        ee={q.name for q in e.free_symbols}&only
        receipt[k]={'prior':len(bb),'packet':len(cc),'total':len(ee),'canceled':sorted(bb-ee),'new':sorted(ee-bb),
                    'changed_still_live':len(bb&cc&ee)}
    a.out.write_text(json.dumps(d,separators=(',',':'))+'\n')
    a.support.write_text(json.dumps(receipt,indent=2)+'\n')
    print(d['literal_total_mu2_1'],receipt,flush=True)

if __name__=='__main__':main()
