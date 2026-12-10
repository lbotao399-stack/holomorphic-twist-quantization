#!/usr/bin/env python3
"""Exact source/rigid order census, rank, reversal and affine-pinch audit."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import permutations
from math import lcm
from pathlib import Path
import argparse
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
J=load('check-open-derivative-g5-mixed-upper-integer')
G=load('group-open-derivative-g5-mixed-upper-integer')

def census():
    keys=set()
    for ch in ('rigid-plus','rigid-minus','source-minus'):
        r=int(ch.startswith('rigid'))
        for p in range(1-r,4):
            for q in range((5-p-r)//2+1):
                c=5-p-r-2*q
                word='c'*c+'q'*q+'r'*r
                for w in set(map(''.join,permutations(word))):
                    for source in ('partial','connection') if p else ('partial',):
                        keys.add((5,ch+'/'+source,p,w,'raw'))
    return keys

@lru_cache(None)
def pinch_check(route):
    assert len(set(route))==len(route) and route[0]==(0,0,0,0)
    matrix=S.Matrix(route[1:])
    if len(route)<=5:
        assert (matrix*matrix.T).det()>0
        assert G.M.pinches(route)==((route,S.S.One),)
    else:
        assert len(route)==6
        aug=S.Matrix([(1,*s,sum(x*x for x in s)) for s in route])
        assert aug.det()!=0
        assert len(G.M.pinches(route))>1

def main():
    a=argparse.ArgumentParser()
    for name in ('lower','upper','audit','unpinned','grouped'):
        a.add_argument(name,type=Path)
    p=a.parse_args()
    lb,ub=p.lower.read_bytes(),p.upper.read_bytes()
    records=json.loads(lb)+json.loads(ub)
    expected=census()
    assert len(records)==len(expected)==128
    assert {tuple(r[:5]) for r in records}==expected
    ind={}
    rank_counts=Counter()
    den=1
    for row in records:
        key=tuple(row[:5])
        for r,terms in row[6]:
            route=tuple(map(tuple,r))
            assert len(route)==len(key[3])+1
            pinch_check(route)
            for e,h,k,z in terms:
                assert (h==k==0 or (k>=1 and h%2==0)) and sum(e)+h<=2*len(route)-5
                rank_counts[h,k]+=1
                val=ind.setdefault((key,route,h,k),{})
                ee=tuple(e)
                assert ee not in val
                xy=J.parts(z)
                den=lcm(den,*(u.denominator for u in xy))
                val[ee]=xy
    assert not den&(den-1)
    rows=[]
    for (key,r,h,k),x in sorted(ind.items()):
        ij={e:tuple(int(den*u) for u in xy) for e,xy in x.items()}
        s,rev=J.orient(r,ij)
        reverse_key=(*key[:3],key[3][::-1],key[4])
        assert {e:tuple(int(den*u) for u in xy) for e,xy in ind[reverse_key,s,h,k].items()}==rev
        if h or k:continue
        ch=key[1].split('/')[0]
        rows.append([ch,0,r,[[e,*xy] for e,xy in sorted(ij.items())]])
    inp={'denominator':den,'groups':rows}
    original,grouped=G.produce(inp)
    meta=dict(lower_sha256=sha256(lb).hexdigest(),upper_sha256=sha256(ub).hexdigest(),
              typed_jobs=len(records),nonzero_jobs=sum(bool(x[6]) for x in records),
              routed_rank_and_reversal_checks=len(ind),rank_and_hat_trace_counts=[[*k,v] for k,v in sorted(rank_counts.items())],
              original_classes=sorted(Counter((ch,len(r)) for (ch,r),x in original.items() if x).items()),
              integrated_classes=sorted(Counter((ch,len(r)) for ch,r,_,_ in grouped).items()))
    for path,d in ((p.audit,meta),(p.unpinned,inp),(p.grouped,{'groups':grouped})):
        path.write_text(json.dumps(d,separators=(',',':'))+'\n')
    print(meta,flush=True)

if __name__=='__main__':
    main()
