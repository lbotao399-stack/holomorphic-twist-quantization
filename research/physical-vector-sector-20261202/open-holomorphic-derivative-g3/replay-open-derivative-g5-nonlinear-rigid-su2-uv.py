#!/usr/bin/env python3
"""Direct nonlinear rigid exterior Wick packets at fixed physical SU(2) probes."""
from argparse import ArgumentParser
from functools import lru_cache
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from multiprocessing import Pool
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
N=SourceFileLoader('minus_source_uv',str(H/'replay-open-derivative-g5-nonlinear-source-minus-su2-uv.py')).load_module()
A,M=N.A,N.M
FAMILIES=('bulk-minus','bulk-plus')

@lru_cache(None)
def configs(n,channel):
    return tuple((t,s,e) for q,t,s,e in A.four_census(order=n) if q==channel)

def key(j):return j[1],*N.jobkey(j)

def work(j):
    label,channel,mom,pol,w,c=j
    assert channel in FAMILIES and len(mom)==4
    M.C.weight=A.weight
    totals=[S.S.Zero,S.S.Zero]
    words=[]
    used=0
    for src,seq,ext in configs(len(mom),channel):
        e=N.Pruned(mom,pol,w,c,True)
        N.PREFIX(e,src,seq,ext,len(mom))
        val=[S.expand(sum((M.dyadic(r.get(i,0)) for r in e.rows.values()),S.S.Zero)
                      *z/M.M.P.D.ANGULAR_SCALE) for i,z in ((0,1),(1,-2))]
        if any(val):words.append([src.name,[x.name for x in seq],*map(str,val)])
        for i,z in enumerate(val):totals[i]+=z
        used+=e.used
    return [channel,label,c,str(M.dyadic(w)),used,[str(S.expand(-x/4)) for x in totals],words]

def main():
    p=ArgumentParser()
    for n in ('basis','reference_dir','out'):p.add_argument(n,type=Path)
    p.add_argument('--workers',type=int,default=6)
    a=p.parse_args()
    points=tuple(map(tuple,json.loads(a.basis.read_text())['physical_rank7_probes']))
    fixed=A.E.M.V.R.settings(5)[2]
    per_probe=[[j for j in A.E.sewings(5,c) if j[1] in FAMILIES] for c in points]
    unique={}
    for group in per_probe:
        for j in group:
            q=key(j)
            if q in unique:assert A.E.exact(unique[q])==A.E.exact(j)
            unique[q]=j
    sig=sha256(json.dumps(list(map(A.E.exact,unique.values())),sort_keys=True).encode()).hexdigest()
    prior={}
    for l in ('01','02','04'):
        for r in json.loads((a.reference_dir/f'g5-nonlinear-word-{l}-rigid-summary.json').read_text())['packets']:
            k=(r['family'],r['pair'],tuple(r['colors']))
            assert k not in prior
            prior[k]=tuple(map(S.sympify,(r['literal_pole'],r['literal_explicit_hat_finite'])))
    historic={key(j):prior[key(j)[:3]] for j in per_probe[points.index(fixed)]}
    assert len(historic)==len(prior)==5
    got={}
    jn=a.out.with_suffix('.jsonl')
    if jn.exists():
        for h,r in map(json.loads,jn.read_text().splitlines()):
            k=r[0],r[1],tuple(r[2]),r[3]
            assert sig==h and k in unique and k not in got
            got[k]=r
    pending=[j for k,j in unique.items() if k not in got]
    with Pool(a.workers) as pool,jn.open('a',buffering=1) as f:
        for row in pool.imap_unordered(work,pending,chunksize=1):
            k=row[0],row[1],tuple(row[2]),row[3]
            if k in historic:assert tuple(map(S.sympify,row[5]))==historic[k],(row,historic[k])
            got[k]=row
            f.write(json.dumps([sig,row],separators=(',',':'))+'\n')
            print(len(got),len(unique),k,row[5],flush=True)
    assert set(got)==set(unique)
    out={'scope':'Nonlinear exterior pair sewing with the two rigid insertion components; not the two-gaugino or vector-antifield sewing, nor the entire incoming packet.',
         'historical_fixed_scalar_comparisons':2*len(historic),
         'physical_probe_sewings':[[c,list(map(key,js))] for c,js in zip(points,per_probe)],
         'literal_pole_and_explicit_hat_each_probe':{
             ch:[[str(S.expand(sum((S.sympify(got[key(j)][5][i]) for j in js if j[1]==ch),S.S.Zero))) for i in (0,1)]
                 for js in per_probe] for ch in FAMILIES},
         'independent_loop_packets':len(got),'rows':[got[k] for k in sorted(got)]}
    a.out.write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':main()
