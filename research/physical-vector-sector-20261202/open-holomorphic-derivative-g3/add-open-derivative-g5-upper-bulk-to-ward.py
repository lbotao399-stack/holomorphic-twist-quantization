#!/usr/bin/env python3
"""Add disjoint valence-five bulk packets, with the incoming bulk sign."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def mod(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
F=mod('combine-open-derivative-g5-gluino-pair-and-previous-linear')
T=mod('check-open-derivative-g5-transfer-master-labels')

def main():
    p=ArgumentParser()
    for k in ('base','bulk','output'):p.add_argument(k,type=Path)
    a=p.parse_args()
    d=json.loads(a.base.read_text())
    receipt=a.bulk.read_bytes()
    rows=json.loads(receipt)['packets']
    assert len({(r['channel'],r['spectator']) for r in rows})==len(rows)
    before=d['literal_total_mu2_1'][-1]
    orders=[before[0]]
    val=complex(before[1])
    x,xr=F.decode(d['signed_exact_mu2_1_including_hat'])
    b=S.S.Zero
    for r in rows:
        ch,slot=r['channel'],r['spectator']
        assert ch in ('Euler','rigid') and slot in ('1','3','4')
        key='bulk5_'+ch.lower()+'_'+slot
        assert key not in d['included']
        d['included'].append(key)
        e,er=F.decode(r['signed_exact_mu2_1_including_hat'])
        b+=e
        xr.update(er)
        n,z=r['literal_finite_mu2_1'][-1]
        orders.append(n); val+=complex(z)
        for k in ('literal_pole','literal_explicit_hat_finite'):
            d[k]=str(S.expand(S.sympify(d[k])+S.sympify(r[k])))
    b=S.expand(b)
    true={k for n,g in T.census(T.PRIMARY)['scalar_labels'].items() for k in g['true_only']}
    assert not {z.name for z in b.free_symbols}&true
    d['signed_exact_mu2_1_including_hat']=F.export(S.expand(x+b),xr)
    d['scope']+='; now includes bulk5 '+', '.join(r['channel']+'/'+r['spectator'] for r in rows)
    d['literal_total_mu2_1']=[[orders,str(val)]]
    d['source_sha256'][a.bulk.name]=sha256(receipt).hexdigest()
    a.output.write_text(json.dumps(d,separators=(',',':'))+'\n')
    print(d['literal_pole'],d['literal_explicit_hat_finite'],str(val),flush=True)

if __name__=='__main__':
    main()
