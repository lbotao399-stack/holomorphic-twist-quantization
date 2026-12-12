#!/usr/bin/env python3
"""Per-Wick-word checkpoint for shared-color angular integration."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from multiprocessing import Pool
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
W=SourceFileLoader('shared_shards',str(H/'replay-open-derivative-g5-nonlinear-shared-color-uv.py')).load_module()
P,A,R,M=W.P,W.A,W.R,W.M
JOBS=[]
def expand(group):
    (label,ch),jobs=group
    _,_,mom,pol,_,_=jobs[0]
    assert all(np.array_equal(m,mom) and np.array_equal(p,pol) for _,_,m,p,_,_ in jobs)
    col=tuple(sorted({tuple(j[-1]) for j in jobs}))
    conf=P.configs(4,ch) if ch in P.FAMILIES else R.configs(4,ch)
    return [(label,ch,k,src,seq,ext,mom,pol,col) for k,(src,seq,ext) in enumerate(conf) if seq]

def work(i):
    label,ch,k,src,seq,ext,mom,pol,col=JOBS[i]
    r=W.Shared(mom,pol,col,True)
    P.typed_run(r,src,seq,ext,4)
    res=r.sum.tolist()
    r.packed_vertex.cache_clear()
    return [i,label,ch,k,src.name,[x.name for x in seq],res,r.bound,r.checked_packs]

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('basis',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--family',action='append',required=True)
    p.add_argument('--pair',action='append')
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--scalar',action='append',type=Path,default=[])
    a=p.parse_args()
    pts=json.loads(a.basis.read_text())['physical_rank7_probes']
    gs=defaultdict(dict)
    for c in pts:
        for j in A.E.sewings(5,c):
            label,ch,*_=j
            if ch not in a.family or len(label)!=2 or a.pair and label not in a.pair:continue
            k=R.key(j)
            if k in gs[label,ch]:assert A.E.exact(gs[label,ch][k])==A.E.exact(j)
            gs[label,ch][k]=j
    global JOBS
    groups=[(k,list(j.values())) for k,j in sorted(gs.items())]
    JOBS=[task for group in groups for task in expand(group)]
    sig=sha256(json.dumps([[k,[A.E.exact(j) for j in js]] for k,js in groups]+
                         [[l,ch,k,src.name,[q.name for q in seq]]
                          for l,ch,k,src,seq,_,_,_,_ in JOBS],sort_keys=True).encode()).hexdigest()
    jn=a.output.with_suffix('.jsonl')
    bank={}
    if jn.exists():
        for h,r in map(json.loads,jn.read_text().splitlines()):
            i,l,ch,k,*_=r
            assert h==sig and i not in bank and (l,ch,k)==tuple(JOBS[i][:3])
            bank[i]=r
    with Pool(a.workers) as pool,jn.open('a',buffering=1) as f:
        for r in pool.imap_unordered(work,[i for i in range(len(JOBS)) if i not in bank],chunksize=1):
            bank[r[0]]=r
            f.write(json.dumps([sig,r],separators=(',',':'))+'\n')
            if len(bank)%16==0 or r[-2]:print(len(bank),len(JOBS),r[:6],r[-2:],flush=True)
    assert len(bank)==len(JOBS)
    scalars={}
    for file in a.scalar:
        for h,r in map(json.loads,file.read_text().splitlines()):
            ch,l,c,w,_,v,_=r
            assert (ch,l,tuple(c),w) not in scalars
            scalars[ch,l,tuple(c),w]=v
    rows=[]
    checks=[]
    norm=W.SCALE*M.M.P.D.ANGULAR_SCALE
    for (l,ch),js in groups:
        col=tuple(sorted({tuple(j[-1]) for j in js}))
        totals=np.zeros((2,2,len(col)),dtype=object)
        words=[]
        for _,label,channel,k,src,seq,z,bound,tested in sorted(bank.values()):
            if (l,ch)!=(label,channel):continue
            d=np.array(z,dtype=object)
            totals+=d
            if np.any(d):words.append([k,src,seq,z,bound,tested])
        result=[]
        for j in js:
            key=R.key(j)
            value=[str(S.expand(-coef*M.dyadic(j[-2])*(S.Integer(u)+S.I*S.Integer(v))/(4*norm)))
                   for (u,v),coef in zip(totals[:,:,col.index(tuple(j[-1]))],(1,-2))]
            if key in scalars:
                assert scalars[key]==value,(key,value,scalars[key])
                checks.append([key,value])
            result.append([key,value])
        rows.append([l,ch,col,result,words])
    a.output.write_text(json.dumps({'scope':'Selected nonlinear exterior angular integrals only.',
        'scale':W.SCALE,'independent_scalar_replay':checks,'rows':rows},indent=1)+'\n')
    print('checked scalar coordinates:',2*len(checks),flush=True)
if __name__=='__main__':main()
