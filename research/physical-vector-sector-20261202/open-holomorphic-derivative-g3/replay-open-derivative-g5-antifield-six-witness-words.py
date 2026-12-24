#!/usr/bin/env python3
"""Only Wick-contract six-factor routes that can contribute to the witness cuts."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from multiprocessing import Pool
from pathlib import Path
import json

H=Path(__file__).resolve().parent
def load(n):
    return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
A=load('shard-open-derivative-g5-gaugino-antifield')
D=load('check-open-derivative-g5-antifield-six-target-cuts')
ROUTES=set()

class Selected(A.PrefixBarred):
    def evaluate(self,terms,legs,lines,assign,ext,res):
        assert len(terms)==6 and len(assign)==5
        order=[None]*5
        for (vertex,_),i in assign.items():
            assert 1<=vertex<=5 and order[vertex-1] is None
            order[vertex-1]=ext[i][1]
        assert sorted(order)==list(range(5))
        if tuple(order) in ROUTES:
            super().evaluate(terms,legs,lines,assign,ext,res)

def main():
    p=ArgumentParser()
    p.add_argument('baseline',type=Path)
    p.add_argument('full_word_reference',type=Path)
    p.add_argument('target_word_journal',type=Path)
    p.add_argument('--worker-count',type=int,default=2)
    p.add_argument('--limit',type=int)
    p.add_argument('--only-box')
    p.add_argument('--word')
    p.add_argument('--channel',choices=('rigid-plus','rigid-minus'))
    args=p.parse_args()
    names=json.loads(args.baseline.read_text())['box']['unreachable_signed_curvature_coefficients']
    assert not args.only_box or args.only_box in names
    candidates=D.census(D.T.PRIMARY,[args.only_box] if args.only_box else names)
    ROUTES.update(w for w_ix in candidates.values() for w,_ in w_ix)
    allowed={D.routes(D.T.PRIMARY,w) for w in ROUTES}
    A.PrefixBarred=Selected
    jobs=tuple(sorted(tuple(j) for j in A.A.jobs(5,True)))
    assert len(jobs)==10
    references={}
    for line in args.full_word_reference.read_text().splitlines():
        _,r=json.loads(line)
        if tuple(r[:5]) in jobs:
            references[tuple(r[:5])]=[x for x in r[6] if tuple(map(tuple,x[0])) in allowed]
    sig=sha256(repr((sorted(ROUTES),jobs,'selected-wick-hexagon-words-v1')).encode()).hexdigest()
    saved={}
    if args.target_word_journal.exists():
        for line in args.target_word_journal.read_text().splitlines():
            h,r=json.loads(line)
            k=tuple(r[:5])
            assert h==sig and k in jobs and k not in saved
            saved[k]=r
    # First verify filtering against one complete word; then prioritize missing
    # full words, using the complete journal for every word already available.
    controls=sorted(references)
    missing=[k for k in jobs if k not in saved and k not in references]
    missing.sort(key=lambda k:(k[3]!='rcccc',k[3],k[1]))
    if args.word or args.channel:
        todo=[k for k in jobs if k not in saved and (not args.word or k[3]==args.word) and (not args.channel or k[1].split('/')[0]==args.channel)]
    else:
        todo=([controls[0]] if not saved else [])+missing
    if args.limit is not None:todo=todo[:args.limit]
    frag=args.target_word_journal.with_suffix(".fragments.jsonl")
    parts={}
    if frag.exists():
        for line in frag.read_text().splitlines():
            h,x=json.loads(line)
            k,source,partition=tuple(x[0]),x[1],x[2]
            key=k,source,partition
            assert h==sig and k in jobs and 0<=source<len(A.source(k)[1]) and 0<=partition<4
            assert key not in parts
            parts[key]=x
    with Pool(args.worker_count) as pool,args.target_word_journal.open('a',buffering=1) as fp,frag.open('a',buffering=1) as fj:
        for k in todo:
            it=[(k,j,True,4,s) for j in range(len(A.source(k)[1])) for s in range(4)]
            missing=[x for x in it if (x[0],x[1],x[4]) not in parts]
            for x in pool.imap_unordered(A.work,missing,chunksize=1):
                label=tuple(x[0]),x[1],x[2]
                assert label not in parts
                parts[label]=x
                fj.write(json.dumps([sig,x],separators=(',',':'))+'\n')
                print(k,x[1],x[2],x[3],len(x[4]),flush=True)
            rows=[parts[x[0],x[1],x[4]] for x in it]
            n,rr=A.accumulate((r[3],r[4]) for r in rows)
            typed={D.routes(D.T.PRIMARY,w) for w in ROUTES if w[k[3].index('r')]==0}
            assert all(tuple(map(tuple,r)) in typed for r,_ in rr)
            if k in references:assert rr==references[k],k
            fp.write(json.dumps([sig,[*k,n,rr]],separators=(',',':'))+'\n')
            print(k,n,len(rr),'validated against full words' if k in references else 'target routes only',flush=True)
if __name__=='__main__':main()
