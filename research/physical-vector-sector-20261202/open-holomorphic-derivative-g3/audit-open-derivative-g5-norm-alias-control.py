#!/usr/bin/env python3
"""Track proper-subset norm aliases to an independently nondegenerate probe."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import combinations,permutations
from pathlib import Path
import json

H=Path(__file__).resolve().parent
def mod(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
T=mod('check-open-derivative-g5-transfer-master-labels')
O=mod('check-open-derivative-g5-outgoing-route-geometry')
P=T.PRIMARY
NEW=(*P[:4],(2,1,-2,1))
Z=(0,0,0,0)

def sums(p):
    return [tuple(sum(p[j][k] for j in range(5) if m>>j&1) for k in range(4)) for m in range(32)]
def shifts(blocks,g):
    r=[Z]
    for m in blocks:r.append(T.plus(r[-1],g[m]))
    return tuple(r)
def nodes(p):
    return shifts([1<<j for j in p],sums(NEW))
def min_dets():
    six=set();five=[]
    for w in permutations(range(5)):
        n=nodes(w)
        six.add(w)
        x=O.det([(1,*v,O.dot(v,v)) for v in n])
        assert x
        for ss in combinations(n,5):
            z=O.det([(1,*v) for v in ss])
            assert z
            five.append(abs(z))
    assert len(six)==120 and len(five)==720
    return {'six_shift_checks':120,'min_abs_six_determinant':min(
        abs(O.det([(1,*v,O.dot(v,v)) for v in nodes(w)])) for w in six),
        'five_shift_checks':720,'min_abs_five_determinant':min(five)}

def support_routes(r,n):
    return {T.label(v) for v in combinations(tuple(sorted(set(map(tuple,r)))),n)}

def main():
    p=ArgumentParser()
    for k in ('closure','outgoing','bulk','gauge_journal','output'):p.add_argument(k,type=Path)
    a=p.parse_args()
    source=a.closure.read_bytes()
    data=json.loads(source)['masters']
    old=sums(P);new=sums(NEW);control=sums(T.CONTROL)
    assert new[31]!=(0,0,0,0) and O.dot(new[31],new[31])==37
    assert all(O.dot(q,q)!=37 for q in new[1:31]) and all(q!=Z for q in new[1:])
    oc=json.loads(a.outgoing.read_text())
    assert tuple(map(tuple,oc['external_momenta']))==P
    profiles={tuple(p) for r in oc['census']['gauge']['rows'] for p in r[3] if len(p) in (5,6)}
    candidate=set(O.packets(P,profiles))
    journal=[json.loads(s)[1] for s in a.gauge_journal.read_text().splitlines()]
    hits={}
    for n,k in [(3,'triangle'),(4,'box')]:
        labels=set(data[k]['remaining_nonzero_proper_subset_aliases'])
        by=defaultdict(set)
        for blocks in permutations(range(1,32),n-1):
            if any(i&j for i,j in combinations(blocks,2)):continue
            m=sum(blocks);r=shifts(blocks,old)
            label=T.label(r)
            if label not in labels:continue
            by[label].add((m,T.label(shifts(blocks,new)),T.label(shifts(blocks,control))))
        assert set(by)==labels
        known={l for r in candidate for l in support_routes(r,n)}
        bulk=json.loads(a.bulk.read_text())
        for r in bulk['tree_sewings']:
            # A selected cycle interval can only contain a proper subset of
            # the closed endpoint. Show not even a norm-30 candidate exists.
            q=tuple(map(tuple,r[5]))
            assert all(sum(v[j] for v in q)==0 for j in range(4))
            for i in range(1,len(q)):
                for block in combinations(q,i):
                    v=tuple(map(sum,zip(*block)))
                    assert O.dot(v,v)!=30
        for l,z in sorted(by.items()):
            (m,target,other),=z
            slots=''.join(str(i) for i in range(5) if m>>i&1)
            assert m<31 and target!=l and slots[-1]=='4' and not {'0','2'}<=set(slots)
            assert l in known
            # Actual raw journal route support (not the nonzero reduced coefficient).
            actual=[]
            for row in journal:
                if any(l in support_routes(rr[0],n) for rr in row[6]):
                    actual.append([row[0],row[1],row[2]])
            hits[l]={'active_slots':slots,'new_slot4_label':target,
                     'previous_slot2_label':other,'gauge_high_support':True,
                     'bulk_support':False,'already_seen_in_gauge_raw_words':actual}
    c=Counter(r['active_slots'] for r in hits.values())
    assert c=={'134':6,'0134':6,'1234':4}
    assert sum(k==r['previous_slot2_label'] for k,r in hits.items())==12
    d=min_dets()
    assert d['min_abs_six_determinant']==4 and d['min_abs_five_determinant']==1
    report={'closure_sha256':sha256(source).hexdigest(),'control_probe':NEW,
            'control_full_transfer_squared_norm':37,'control_aliases':0,
            'fixed_primary_active_slot_counts':dict(c),'control_determinants':d,
            'gauge_raw_words_available':len(journal),'master_map':hits}
    a.output.write_text(json.dumps(report,indent=2)+'\n')
    print(dict(c),d,len(journal),sum(bool(r['already_seen_in_gauge_raw_words']) for r in hits.values()),flush=True)
if __name__=='__main__':
    main()
