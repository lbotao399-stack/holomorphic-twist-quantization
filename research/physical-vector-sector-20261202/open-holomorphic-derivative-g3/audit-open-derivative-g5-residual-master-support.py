#!/usr/bin/env python3
"""Find which residual masters have support in currently unfinished families."""
from argparse import ArgumentParser
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import combinations,permutations
from pathlib import Path
import json
import sympy as S
H=Path(__file__).resolve().parent
def mod(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
T=mod('check-open-derivative-g5-transfer-master-labels')
O=mod('check-open-derivative-g5-outgoing-route-geometry')

def cycles(p):
    def accum(q):
        r=[(0,0,0,0)]
        for u in q[:-1]:
            r.append(T.plus(r[-1],u))
        assert T.plus(r[-1],q[-1])==(0,0,0,0)
        return O.canon(r)
    return {accum(q) for q in permutations(p)}
def kinematic(geos):
    out=defaultdict(set)
    for n in (2,3,4):
        for r in geos:
            for v in combinations(tuple(sorted(set(r))),n):
                if n==2:out[n].update(S.factorint(T.dist(*v)))
                else:out[n].add(T.label(v))
    return out

def main():
    p=ArgumentParser()
    for k in ('ward','ordinary_outgoing_census','bulk_census','out'):p.add_argument(k,type=Path)
    p.add_argument('--bulk-slots',nargs='*',choices=('1','3','4'),default=('3','4'))
    a=p.parse_args()
    w=json.loads(a.ward.read_text())['signed_exact_mu2_1_including_hat']
    oc=json.loads(a.ordinary_outgoing_census.read_text())
    assert tuple(map(tuple,oc['external_momenta']))==T.PRIMARY
    profiles={tuple(p) for r in oc['census']['gauge']['rows'] for p in r[3] if len(p) in (5,6)}
    gg=kinematic(set(O.packets(T.PRIMARY,profiles)))
    bulk=defaultdict(set)
    for n,ch,slot,*_,mom,pol,ext in json.loads(a.bulk_census.read_text())['tree_sewings']:
        if n==5 and slot in a.bulk_slots:bulk[slot].update(cycles(tuple(map(tuple,mom))))
    assert set(bulk)==set(a.bulk_slots)
    known={'gauge_high':gg}|{f'bulk5_{k}':kinematic(v) for k,v in bulk.items()}
    data={}
    for n,k in [(4,'box'),(3,'triangle'),(2,'bubble_log')]:
        table=w[k+'_coefficients']
        by=defaultdict(list)
        for label in sorted(table):
            key=int(label.removeprefix("log_")) if n==2 else label
            supported=tuple(t for t,z in known.items() if key in z[n])
            by['+'.join(supported) or 'uncovered'].append(label)
        data[k]={'counts':{k:len(v) for k,v in sorted(by.items())},
                 'by_candidate_family':dict(sorted(by.items()))}
    a.out.write_text(json.dumps({'scope':'kinematic upper bound, not a numerator or a completeness claim; bubble scales are prime-factored',
                                 'remaining_bulk_slots':a.bulk_slots,'residual':data},indent=2)+'\n')
    print({k:r['counts'] for k,r in data.items()},flush=True)

if __name__=='__main__':
    main()
