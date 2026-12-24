#!/usr/bin/env python3
"""Recompute the nonlinear minus-source exterior packet at open SU(2) color."""
from argparse import ArgumentParser
from functools import lru_cache
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from multiprocessing import Pool
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n.replace('-','_'),str(H/(n+'.py'))).load_module()
A=load('replay-open-derivative-g5-nonlinear-incoming')
M=A.M
PREFIX=load('shard-open-derivative-g5-gaugino-antifield').PrefixBarred.run

class Pruned(M.Ring):
    def evaluate(self,terms,legs,lines,assign,ext,res):
        possible=sum(terms[v].slots[j].f=='L' for (v,j),_ in lines)
        possible+=sum((v,j) not in assign for v,t in enumerate(terms)
                      for j in (*t.mom_slots,*(k for k,_ in t.hat_mom)))
        if possible+4>=2*len(lines):
            super().evaluate(terms,legs,lines,assign,ext,res)

@lru_cache(None)
def configs(order):
    return tuple((src,seq,ex) for ch,src,seq,ex in A.four_census(order=order) if ch=='source-minus')

def jobkey(j):
    return j[0],tuple(j[-1]),str(M.dyadic(j[-2]))

def work(j):
    label,channel,mom,pol,w,c=j
    M.C.weight=A.weight
    assert channel=='source-minus' and len(mom)==4
    ans=[S.S.Zero,S.S.Zero]
    used=0
    explicit=[]
    for src,seq,ext in configs(len(mom)):
        # The oriented prefix prunes illegal species paths before contracting.
        # Its only legal external legs here are the inert D and the vectors.
        e=Pruned(mom,pol,w,c,True)
        PREFIX(e,src,seq,ext,len(mom))
        val=[S.expand(sum((M.dyadic(r.get(i,0)) for r in e.rows.values()),S.S.Zero)
                      *z/M.M.P.D.ANGULAR_SCALE) for i,z in ((0,1),(1,-2))]
        if any(val):explicit.append([src.name,[x.name for x in seq],*map(str,val)])
        for i,x in enumerate(val):ans[i]+=x
        used+=e.used
    return [label,list(c),str(M.dyadic(w)),used,[str(S.expand(-x/4)) for x in ans],explicit]

def main():
    p=ArgumentParser()
    for n in ('basis','reference','out'):p.add_argument(n,type=Path)
    p.add_argument('--workers',type=int,default=2)
    a=p.parse_args()
    points=tuple(map(tuple,json.loads(a.basis.read_text())['physical_rank7_probes']))
    fixed=A.E.M.V.R.settings(5)[2]
    per_probe=[[j for j in A.E.sewings(5,c) if j[1]=='source-minus'] for c in points]
    memo={}
    for group in per_probe:
        for j in group:
            k=jobkey(j)
            if k in memo:assert A.E.exact(memo[k])==A.E.exact(j)
            memo[k]=j
    todo=list(memo.values())
    sig=sha256(json.dumps(list(map(A.E.exact,todo)),sort_keys=True).encode()).hexdigest()
    keys=set(memo)
    assert len(keys)==len(todo)
    prior={(r['pair'],tuple(r['colors'])):tuple(map(S.sympify,(r['literal_pole'],r['literal_explicit_hat_finite'])))
           for r in json.loads(a.reference.read_text())['packets']}
    historic={jobkey(j):prior[j[0],tuple(j[-1])] for j in per_probe[points.index(fixed)]}
    assert len(historic)==len(prior)
    got={}
    jn=a.out.with_suffix('.jsonl')
    if jn.exists():
        for h,r in map(json.loads,jn.read_text().splitlines()):
            key=r[0],tuple(r[1]),r[2]
            assert sig==h and key in keys and key not in got
            got[key]=r
    pending=[j for j in todo if jobkey(j) not in got]
    with Pool(a.workers) as pool,jn.open('a',buffering=1) as handle:
        for row in pool.imap_unordered(work,pending):
            k=row[0],tuple(row[1]),row[2]
            if k in historic:assert tuple(map(S.sympify,row[4]))==historic[k],(row,historic[k])
            got[k]=row
            handle.write(json.dumps([sig,row],separators=(',',':'))+'\n')
            print(len(got),len(keys),k,row[4],flush=True)
    d={'scope':'Only the nonlinear source-minus pair sewing; no other incoming packet or Ward result.',
       'physical_probe_sewings':[[c,list(map(jobkey,group))] for c,group in zip(points,per_probe)],
       'literal_sum_at_each_probe':[[str(S.expand(sum((S.sympify(got[jobkey(j)][4][i]) for j in group),S.S.Zero))) for i in (0,1)] for group in per_probe],
       'independent_loop_packets':len(got),'row_literal_uv_and_hat':list(got.values())}
    a.out.write_text(json.dumps(d,indent=1)+'\n')
if __name__=='__main__':main()
