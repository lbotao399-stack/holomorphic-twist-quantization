#!/usr/bin/env python3
"""Direct and reduced independent checks on a complete lower antifield packet."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from math import fsum,lcm
from multiprocessing import Pool
from pathlib import Path
import json

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
C=load('check-open-derivative-g5-ordinary-gaugino-antifield')
L=load('check-open-derivative-g5-gluino-pair-lower-topology-direct')
def add(xs):
    a=list(xs)
    return complex(fsum(x.real for x in a),fsum(x.imag for x in a))

def selected(k,channel,n):
    return k[1].split('/')[0]==channel and len(k[3])+1==n

def main():
    a=ArgumentParser()
    a.add_argument('journal',type=Path)
    a.add_argument('out',type=Path)
    a.add_argument('--channel',choices=('rigid-plus','rigid-minus','source-minus'),required=True)
    a.add_argument('--propagators',type=int,choices=(2,3,4,5),required=True)
    a.add_argument('--orders',type=int,nargs='+',default=(12,18,24))
    a.add_argument('--workers',type=int,default=1)
    p=a.parse_args()
    expected={k for k in C.census() if selected(k,p.channel,p.propagators)}
    raw=p.journal.read_bytes()
    if not raw.endswith(b'\n'):raw=raw[:raw.rfind(b'\n')+1]
    by_key={}
    signature=None
    for line in raw.splitlines():
        sig,row=json.loads(line)
        k=tuple(row[:5])
        if k not in expected:continue
        if signature is None:signature=sig
        assert sig==signature and k not in by_key
        by_key[k]=row
    assert set(by_key)==expected,(len(by_key),len(expected))
    ind={}
    den=1
    evanescent_terms=0
    for k,r in sorted(by_key.items()):
        for rr,terms in r[6]:
            route=tuple(map(tuple,rr))
            assert len(route)==p.propagators
            C.pinch_check(route)
            for e,h,ev,z in terms:
                assert (h==ev==0 or (ev>=1 and h%2==0)) and sum(e)+h<=2*len(route)-5
                evanescent_terms+=int(ev>0)
            val={tuple(e):C.J.parts(z) for e,h,ev,z in terms if h==ev==0}
            assert len(val)==sum(h==ev==0 for e,h,ev,z in terms)
            if not val:continue
            assert (k,route) not in ind
            den=lcm(den,*(u.denominator for xy in val.values() for u in xy))
            ind[k,route]=val
    def integer_poly(x):return {e:tuple(int(den*u) for u in xy) for e,xy in x.items()}
    all_rows=[]
    parts=defaultdict(list)
    for (key,r),x in sorted(ind.items()):
        i=integer_poly(x)
        s,rev=C.J.orient(r,i)
        revkey=(*key[:3],key[3][::-1],key[4])
        assert integer_poly(ind[revkey,s])==rev
        row=[p.channel,0,r,[[e,*xy] for e,xy in sorted(i.items())]]
        all_rows.append(row)
        parts[(key[1].split('/')[1],key[2],key[3].count('q'))].append(row)
    originals,groups=C.G.produce({'denominator':den,'groups':all_rows})
    assert len(groups)==sum(bool(x) for x in originals.values())
    tasks={(tuple(map(tuple,r)),d,tuple((tuple(e),x,y) for e,x,y in pr),tuple(p.orders))
           for _,r,d,pr in groups}
    split={}
    for label,rows in sorted(parts.items()):
        _,gp=C.G.produce({'denominator':den,'groups':rows})
        split[label]={(tuple(map(tuple,r)),d,tuple((tuple(e),x,y) for e,x,y in pr),tuple(p.orders))
                      for _,r,d,pr in gp}
        tasks |= split[label]
    tasks=sorted(tasks)
    if p.workers==1:
        data=dict(zip(tasks,map(L.calc,tasks)))
    else:
        with Pool(p.workers) as pool:
            data=dict(zip(tasks,pool.map(L.calc,tasks,chunksize=1)))
    def calc(ts):
        vals=[data[k] for k in sorted(ts)]
        m=add(v[3] for v in vals)
        q=[add(v[4][i] for v in vals) for i in range(len(p.orders))]
        assert abs(q[-1]-m)/4<1e-7,(m,q)
        return dict(canonical_groups=len(vals),literal_reduced=str(-m/4),
                    direct=[[n,str(-v/4),abs(v-m)/4] for n,v in zip(p.orders,q)])
    keys={(tuple(map(tuple,r)),d,tuple((tuple(e),x,y) for e,x,y in pr),tuple(p.orders))
          for _,r,d,pr in groups}
    receipt=dict(channel=p.channel,propagators=p.propagators,input_journal_prefix_sha256=sha256(raw).hexdigest(),
                 typed_jobs=len(by_key),exact_reversals=len(ind),evanescent_terms_checked=evanescent_terms,total=calc(keys),
                 classes=[dict(source=k[0],source_order=k[1],quartic_vertices=k[2],**calc(x))
                          for k,x in sorted(split.items())],
                 dim_reduced_rows=[[r,f,rep] for t in sorted(keys) for r,f,rep,*_ in [data[t]]])
    p.out.write_text(json.dumps(receipt,indent=2)+'\n')
    print({k:v for k,v in receipt.items() if k!='dim_reduced_rows'},flush=True)

if __name__=='__main__':main()
