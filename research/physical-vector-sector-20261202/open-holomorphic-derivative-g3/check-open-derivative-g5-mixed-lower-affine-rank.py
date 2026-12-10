#!/usr/bin/env python3
"""Exact ordered-partition audit of the lower mixed denominators at the fixed probe."""
from collections import Counter
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import product
import json
from pathlib import Path
import argparse
import sympy as S

H=Path(__file__).resolve().parent
L=SourceFileLoader("mixed_lower",str(H/"replay-open-derivative-g5-ordinary-mixed-lower.py")).load_module()

def rank_certificate():
    mom,_,_=L.X.P.R.settings(5)
    p=S.Matrix(mom.tolist()).T
    assert p.rank()==4
    (relation,)=p.nullspace()
    assert tuple(relation)==(3,-9,-4,4,1)
    assert 0 not in relation and len(set(relation))==5
    # Exterior legs at the source get label zero and do not increment the
    # routed loop shifts. Active labels encode ordered, disjoint nonempty
    # blocks attached to the non-mixing vertices.
    choices=Counter()
    rankful={}
    for n in (2,3,4):
        for a in product(range(n+1),repeat=5):
            if not set(range(1,n+1)).issubset(a):continue
            idx=tuple(tuple(i for i,j in enumerate(a) if j==t) for t in range(1,n+1))
            # Independent exact Gram check, not using the cofactor argument.
            T=S.Matrix.hstack(*(sum((p[:,i] for i in ids),S.zeros(4,1)) for ids in idx))
            det=(T.T*T).det()
            assert det>0,(n,a)
            if n not in rankful or det<rankful[n][0]:
                rankful[n]=(int(det),a)
            choices[n,0 in a]+=1
    return {"null_relation":list(map(int,relation)),
            "checked_ordered_block_assignments":[[k,int(is_source),n] for (k,is_source),n in sorted(choices.items())],
            "minimum_positive_gram_determinants":[[n,det,a] for n,(det,a) in sorted(rankful.items())]}

def check_journal(path):
    b=path.read_bytes()
    if not b.endswith(b"\n"):b=b[:b.rfind(b"\n")+1]
    checks=Counter()
    memo=set()
    for line in b.splitlines():
        _,r=json.loads(line)
        ch,j,w,h,n,rs=r
        for q,_ in rs:
            a=tuple(dict.fromkeys(map(tuple,q)))
            assert 3<=len(a)<=5 and len(a)==len(q)-1
            assert a[0]==(0,0,0,0)
            if a not in memo:
                m=S.Matrix(a[1:])
                assert (m*m.T).det()>0
                memo.add(a)
            checks[ch,len(a),int("q" in w)]+=1
    return {"complete_line_prefix_sha256":sha256(b).hexdigest(),"job_prefix_rows":len(b.splitlines()),
            "observed_routed_checks":[[*key,v] for key,v in sorted(checks.items())],
            "distinct_ordered_shift_tuples_checked":len(memo)}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("dest",type=Path)
    ap.add_argument("--journal",type=Path)
    a=ap.parse_args()
    d=rank_certificate()
    if a.journal:d["lower_journal_prefix_audit"]=check_journal(a.journal)
    a.dest.write_text(json.dumps(d,indent=1)+"\n")
    print(d,flush=True)

if __name__=="__main__":main()
