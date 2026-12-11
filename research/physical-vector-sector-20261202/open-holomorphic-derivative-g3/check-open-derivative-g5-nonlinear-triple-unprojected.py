#!/usr/bin/env python3
"""Keep all Lorentz components and all Lie color networks in the triple UV test."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import numpy as np

H=Path(__file__).resolve().parent
D=SourceFileLoader('triple_unprojected',str(H/'check-open-derivative-g5-nonlinear-antifield-degree.py')).load_module()
M,A=D.M,D.A

class Unprojected(M.Ring):
    def __init__(self,job):
        _,_,p,q,w,c=job
        super().__init__(p,q,w,c,True)
        self.hist=Counter()
        self.active=defaultdict(lambda:np.zeros((2,2,4,4,4),dtype=object))
    def evaluate(self,terms,legs,lines,assign,ext,_):
        n=len(terms)
        rank=sum(terms[v].slots[j].f=='L' for (v,j),_ in lines)
        rank+=sum((v,j) not in assign for v,t in enumerate(terms)
                  for j in (*t.mom_slots,*(k for k,_ in t.hat_mom)))
        if rank+4<2*n:return
        assert rank+4==2*n
        self.hist['rank_saturated_sites']+=1
        c=self.colour(terms,lines,assign,ext)
        if c is None:
            self.hist['zero_color_structure']+=1
            return
        raw=defaultdict(lambda:defaultdict(dict))
        M.B.Ring.evaluate(self,terms,legs,lines,assign,ext,raw)
        net=np.zeros((2,2,4,4,4),dtype=object)
        for tags in raw.get(c[1],{}).values():
            for tag,v in tags.items():
                if tag>1:continue
                assert v.shape==(4,4,4),v.shape
                for j,q in enumerate((v.real,v.imag)):
                    m=q*1024
                    assert np.all(np.isfinite(m)) and np.max(np.abs(m))<2**52 and np.all(m==m.astype(np.int64))
                    net[tag,j]+=m.astype(np.int64).astype(object)
        if not np.any(net):
            self.hist['sitewise_zero_open_lorentz']+=1
            return
        self.hist['nonzero_open_lorentz_sites']+=1
        r=np.zeros((n,3),dtype=int)
        for (v,_),j in assign.items():
            if v:r[v:,ext[j][1]]+=1
        route=tuple(sorted(map(tuple,r@self.mom)))
        self.active[repr(c[1]),route]+=net

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    job=next(j for j in A.E.sewings(5) if j[0]=='124')
    counts=Counter()
    words=[]
    whole=defaultdict(lambda:np.zeros((2,2,4,4,4),dtype=object))
    for channel,src,seq,ext in A.four_census(order=3):
        if channel!='vector-antifield':continue
        r=Unprojected(job)
        D.typed_run(r,src,seq,ext,3)
        counts.update(r.hist)
        nz=0
        for k,v in r.active.items():
            if not np.any(v):continue
            nz+=1
            whole[k]+=v
        if r.hist['rank_saturated_sites']:
            words.append([src.name,[v.name for v in seq],r.hist,nz])
        if nz: print(words[-1],flush=True)
    assert counts['rank_saturated_sites']==544
    rows=[[key,val.tolist()] for key,val in sorted(whole.items()) if np.any(val)]
    a.output.write_text(json.dumps({'scope':'UV leading rank only, both BMHV angular tags, each Lorentz index and formal Lie color network uncontracted.',
        'counts':counts,'words':words,'nonvanishing_formal_networks_by_route':rows},indent=1)+'\n')
    print(counts,'remaining routes',len(rows),flush=True)
if __name__=='__main__':main()
