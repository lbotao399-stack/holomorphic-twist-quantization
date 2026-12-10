#!/usr/bin/env python3
"""Track strictly full-transfer master support by exterior pair."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from importlib.machinery import SourceFileLoader
from itertools import permutations,product
from pathlib import Path
import json
H=Path(__file__).resolve().parent
A=SourceFileLoader('transfer',str(H/'audit-open-derivative-g5-remaining-exterior-transfer.py')).load_module()
T=A.T
PAIRS=('12','13','23','24','34')

def support(p,n):
    spans=[(0,0,0,0)] + [A.add(p[j] for j in range(5) if m>>j&1) for m in range(1,32)]
    out=defaultdict(list)
    for a in permutations(range(1,32),n-1):
        if sum(a)!=31 or any(x&y for i,x in enumerate(a) for y in a[i+1:]):continue
        masks=tuple(sum(a[:i]) for i in range(n))
        key=T.label(tuple(spans[m] for m in masks))
        out[key].append(a)
    return out

def main():
    p=ArgumentParser()
    for k in ('baseline','five','out'):p.add_argument(k,type=Path)
    a=p.parse_args()
    b=json.loads(a.baseline.read_text())
    f=json.loads(a.five.read_text())
    assert len(f['masters'])==5 and all(v['signed_residual']=='0' for v in f['masters'].values())
    d={}
    for n,kind in ((4,'box'),(3,'triangle')):
        geos=support(T.PRIMARY,n)
        controls={k:{x:k for x in v} for k,v in support(T.CONTROL,n).items()}
        table={}
        truths=T.census(T.PRIMARY)['scalar_labels'][n]['true_only']
        for k,x in b['signed_exact_mu2_1_including_hat'][kind+'_coefficients'].items():
            if k not in truths or k in f['masters']:continue
            live=set()
            cp=defaultdict(set)
            for block in geos[k]:
                kk,=tuple(ctl for ctl,m in controls.items() if block in m)
                for pair in PAIRS:
                    mask=sum(1<<int(i) for i in pair)
                    if any(q&mask==mask for q in block):
                        live.add(pair)
                        cp[kk].add(pair)
            table[k]={'capable_pairs':sorted(live),'control_labels':{k:sorted(v) for k,v in sorted(cp.items())}}
        d[kind]={'multiplicity':dict(sorted(Counter(len(v['capable_pairs']) for v in table.values()).items())),
                 'single_pair_counts':dict(sorted(Counter(v['capable_pairs'][0] for v in table.values() if len(v['capable_pairs'])==1).items())),
                 'master_routes':table}
    assert d['box']['multiplicity']=={1:36,2:8,3:6}
    assert d['triangle']['single_pair_counts']=={'23':1}
    assert d['box']['master_routes']['box_5_6_25_17_30_13']['capable_pairs']==['23']
    assert d['triangle']['master_routes']['triangle_13_17_30']['capable_pairs']==['23']
    a.out.write_text(json.dumps(d,indent=2)+'\n')
    print({k:(v['multiplicity'],v['single_pair_counts']) for k,v in d.items()},flush=True)

if __name__=='__main__':main()
