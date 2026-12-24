#!/usr/bin/env python3
"""Direct versus reduced triangle for the order-three connection source."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
from math import lcm
import argparse
import json

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()

def compute():
    a=load('replay-open-derivative-g5-ordinary-gaugino-antifield')
    L=load('check-open-derivative-g5-gluino-pair-lower-topology-direct')
    variants=[(5,'rigid-plus/connection',3,w,'raw') for w in ('cr','rc')]
    data=[a.assemble(j) for j in variants]
    J=L.L.J
    den=1
    src={}
    for row in data:
        for r,ts in row[6]:
            pol={tuple(e):J.parts(z) for e,h,k,z in ts if h==k==0}
            assert len(pol)==len(ts) and max(map(sum,pol))<=1
            den=lcm(den,*(v.denominator for x in pol.values() for v in x))
            src[row[3],tuple(map(tuple,r))]=pol
    assert len(src)==8
    inp={'denominator':den,'groups':[]}
    for (word,r),pol in sorted(src.items()):
        x={e:tuple(int(a*den) for a in q) for e,q in pol.items()}
        rr,rev=J.orient(r,x)
        assert {e:tuple(int(a*den) for a in q) for e,q in src[word[::-1],rr].items()}==rev
        inp['groups'].append(['rigid-plus',0,r,[[e,*q] for e,q in sorted(x.items())]])
    _, groups=L.L.G.produce(inp)
    assert len(groups)==4
    done=[L.calc((tuple(map(tuple,r)),d,ts,(12,18,24))) for _,r,d,ts in groups]
    m=sum(t[3] for t in done)
    q=[sum(t[4][i] for t in done) for i in range(3)]
    assert abs(m-q[-1])/4<1e-8
    return {'typed_jobs':len(data),'exact_reversals':len(src),'grouped':len(groups),
            'literal_reduced':str(-m/4),'literal_direct':list(map(str,[-x/4 for x in q])),
            'direct_difference':abs(m-q[-1])/4}

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('dest',type=Path)
    x=p.parse_args()
    receipt=compute()
    x.dest.write_text(json.dumps(receipt,indent=2)+'\n')
    print(receipt,flush=True)
