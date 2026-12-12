#!/usr/bin/env python3
"""Compare independently replayed pure dotted directions before color evaluation."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import sympy as S

from check_two_derivative_mixed_rotation import group

def main():
    p=ArgumentParser(description=__doc__)
    for name in ('raw_first','raw_second','first','second','output'):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    raw=[p.read_bytes() for p in (a.raw_first,a.raw_second)]
    data=list(map(json.loads,raw))
    sums=[json.loads(p.read_bytes()) for p in (a.first,a.second)]
    assert [d['direction'] for d in data]==[0,1]
    assert [d['direction'] for d in sums]==[0,1]
    assert all(h['source_sha256']==sha256(b).hexdigest() for h,b in zip(sums,raw))
    assert all(len(d['rows'])==3091 for d in data)
    rot={}
    for label,js in (('Lb',(0,1)),('Vp',(2,3))):
        for j in js:
            x,y=(S.Symbol(f'{label}{j}_{k}') for k in (0,1))
            rot[x],rot[y]=y,-x

    bad=[]
    words=Counter()
    nonzero=Counter()
    z=S.S.Zero
    for r,s in zip(*(d['rows'] for d in data)):
        assert r[:3]==s[:3]
        if not (r[-1] or s[-1]):
            continue
        x,y=map(group,(r[-1],s[-1]))
        channel=r[1]
        for key in sorted(x.keys()|y.keys()):
            u,v=x.get(key,z),y.get(key,z)
            residual=S.expand(u.xreplace(rot)-v)
            words[channel]+=1
            nonzero[channel]+=bool(u or v)
            if residual:
                bad.append([r[:3],key,str(residual)])

    aggregates={}
    tests=(
        ('operator',*[d['independent_engine_operator_and_bulk']['operator'] for d in sums]),
        ('bulk',*[d['independent_engine_operator_and_bulk']['bulk'] for d in sums]),
        ('physical_projected_sum',*[d['physical_projected_sum'] for d in sums]),
    )
    # The separate operator and bulk totals are stored before holomorphic
    # field projection; that projection is needed for the dotted change below.
    from check_two_derivative_mixed_rotation import G, EXT
    for name,X,Y in tests:
        zero=['0','0']
        checks=0
        for key in sorted(X.keys()|Y.keys()):
            for j,(u,v) in enumerate(zip(X.get(key,zero),Y.get(key,zero))):
                q,r=(G.L.bps_part(S.sympify(t),EXT) for t in (u,v))
                if (name in ('operator','bulk') and j==0) or name=='bulk':
                    assert q==r==0,(name,key,j,q,r)
                residual=S.expand(q.xreplace(rot)-r)
                if residual:
                    bad.append([name,key,j,str(residual)])
                checks+=1
        aggregates[name]=checks
    out={'scope':'Dotted-spin Weyl reflection of the separately replayed pure directions, after holomorphic field projection.',
         'bare_raw_sha256':[sha256(b).hexdigest() for b in raw],
         'independent_projected_word_comparisons':dict(words),
         'nonzero_projected_word_comparisons':dict(nonzero),
         'aggregate_pole_finite_comparisons':aggregates,'mismatches':bad[:20],'mismatch_count':len(bad)}
    a.output.write_text(json.dumps(out,indent=2)+'\n')
    print(out,flush=True)
    assert not bad

if __name__=='__main__':
    main()
