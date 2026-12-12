#!/usr/bin/env python3
"""Audit every possible route interval of the sewn order-five bulk endpoints."""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json

P=((1,0,2,0),(0,1,0,1),(1,-1,1,0),(0,1,0,2),(1,1,-2,1))
def add(xs):
    xs=tuple(xs)
    return tuple(sum(x[k] for x in xs) for k in range(4))
def norm(x):return sum(y*y for y in x)
def sub(n):return [q for m in range(1,n) for q in combinations(range(n),m)]

def main():
    a=ArgumentParser()
    a.add_argument('census',type=Path);a.add_argument('dest',type=Path)
    z=a.parse_args()
    c=json.loads(z.census.read_text())
    true=norm(add(P))
    alias=[r for r in sub(5) if norm(add(P[j] for j in r))==true]
    assert true==30 and alias==[(1,3,4)]
    rows=[]
    for n,ch,s,cs,w,rt,v,ext in c['tree_sewings']:
        spec=tuple(map(int,s))
        act=tuple(j for j in range(5) if j not in spec)
        vec=tuple(map(tuple,rt))
        assert len(vec)==len(act)+1==n
        assert vec[1:]==tuple(P[j] for j in act)
        assert vec[0]==tuple(-a for a in add(P[j] for j in act))
        mask={}
        for r in sub(n):
            x=add(vec[j] for j in r)
            if 0 in r:q=tuple(k for i,k in enumerate(act,1) if i not in r);sign=-1
            else:q=tuple(act[j-1] for j in r);sign=1
            assert q and set(q).isdisjoint(spec)
            assert x==tuple(sign*a for a in add(P[j] for j in q)) and norm(x)>0
            mask.setdefault(q,norm(x))
        hit=[k for k,v in mask.items() if v==true]
        assert not hit,(n,ch,s,hit)
        rows.append([n,ch,s,cs[2],len(mask),sorted(set(mask.values()))])
    assert len(rows)==21
    out={'sewn_packets':len(rows),'full_transfer_norm_squared':true,'proper_subset_alias_zero_based':alias,
         'packets_with_any_norm_30_interval':0,'rows':rows,
         'scope':'Bulk loop sewn through one internal leg to an input tree carrying exterior spectators.'}
    z.dest.write_text(json.dumps(out,indent=1)+'\n')
    print(len(rows),out['packets_with_any_norm_30_interval'],flush=True)

if __name__=='__main__':main()
