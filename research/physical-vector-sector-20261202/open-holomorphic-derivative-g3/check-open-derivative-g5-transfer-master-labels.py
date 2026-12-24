#!/usr/bin/env python3
"""Distinguish true source-transfer scalar routes from mass coincidences."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations,permutations
from pathlib import Path
import json

PRIMARY=((1,0,2,0),(0,1,0,1),(1,-1,1,0),(0,1,0,2),(1,1,-2,1))
CONTROL=(*PRIMARY[:2],(1,-1,1,1),*PRIMARY[3:])
ZERO=(0,0,0,0)
def plus(x,y):return tuple(a+b for a,b in zip(x,y))
def dist(x,y):return sum((a-b)**2 for a,b in zip(x,y))
def label(r):
    N=len(r)
    d=min(tuple(dist(a,b) for a,b in combinations(q,2)) for q in permutations(r))
    return ("box_" if N==4 else "triangle_")+"_".join(map(str,d))

def census(p):
    shifts={m:tuple(sum(p[j][k] for j in range(5) if m & (1<<j)) for k in range(4)) for m in range(1,32)}
    total=shifts[31]
    dist_total=dist(ZERO,total)
    hits={m for m in shifts if dist(ZERO,shifts[m])==dist_total}
    out={}
    for N in (3,4):
        state=defaultdict(set)
        for m in permutations(shifts,N-1):
            if any(a&b for a,b in combinations(m,2)):continue
            r=[ZERO]
            for x in m:r.append(plus(r[-1],shifts[x]))
            ds=[dist(a,b) for a,b in combinations(r,2)]
            assert min(ds)>0
            if dist_total not in ds:continue
            has_full=sum(m)==31
            if has_full:assert r[-1]==total
            state[label(r)].add(has_full)
        out[N]=dict(all_labels=len(state),
                    true_only=sorted(k for k,x in state.items() if x=={True}),
                    proper_only=sorted(k for k,x in state.items() if x=={False}),
                    ambiguous=sorted(k for k,x in state.items() if x=={True,False}))
    return {'full_transfer':total,'square':dist_total,
            'subsets_with_same_square':[[i for i in range(5) if m>>i & 1] for m in sorted(hits)],
            'scalar_labels':out}

def main():
    ap=ArgumentParser()
    ap.add_argument('existing',type=Path)
    ap.add_argument('dest',type=Path)
    a=ap.parse_args()
    v=json.loads(a.existing.read_text())['sum_of_four']
    b=census(PRIMARY);c=census(CONTROL)
    assert b['subsets_with_same_square']==[[1,3,4],[0,1,2,3,4]]
    assert c['subsets_with_same_square']==[[0,1,2,3,4]]
    for N,k in ((3,'triangle'),(4,'box')):
        src=b['scalar_labels'][N]
        named={x for x in v[k+'_coefficients'] if str(b['square']) in x.split('_')[1:]}
        categories=set().union(*(set(src[k]) for k in ('true_only','proper_only','ambiguous')))
        assert named<=categories,(N,named-categories)
        src['in_four_linear_families']={k:len(named.intersection(src[k])) for k in ('true_only','proper_only','ambiguous')}
        assert not c['scalar_labels'][N]['ambiguous'] and not c['scalar_labels'][N]['proper_only']
    a.dest.write_text(json.dumps({'primary':b,'control':c},indent=2)+'\n')
    print('primary mass-matched live labels:',
          {k:x['in_four_linear_families'] for k,x in b['scalar_labels'].items()},flush=True)
    print('control transfer labels:',{k:len(x['true_only']) for k,x in c['scalar_labels'].items()},flush=True)
if __name__=='__main__':main()
