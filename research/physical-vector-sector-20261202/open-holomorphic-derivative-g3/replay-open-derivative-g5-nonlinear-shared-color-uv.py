#!/usr/bin/env python3
"""Reuse the exact Lorentz contraction of each exterior sewing across SU(2) loop colors."""
from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from importlib.machinery import SourceFileLoader

from multiprocessing import Pool
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n.replace('-','_'),str(H/(n+'.py'))).load_module()
P=load('replay-open-derivative-g5-nonlinear-pair-su2-uv')
C=load('check-open-derivative-su2-outgoing-color-vectors')
M,A,R,N=P.M,P.A,P.R,P.N
SCALE=1024

@lru_cache(maxsize=8192)
def colors_for(key,probes):
    c=C.all_colors(key,'ABCDEF')
    return np.array([c[tuple(z-1 for z in p)] for p in probes],dtype=np.int64)

class Shared(M.Ring):
    def __init__(self,mom,pol,probes,pack):
        super().__init__(mom,pol,1,probes[0],True)
        self.probes=probes
        self.pack_enabled=pack
        self.checked_packs=0
        self.sum=np.zeros((2,2,len(probes)),dtype=np.int64)
        self.bound=0
    @lru_cache(maxsize=2048)
    def packed_vertex(self,t,local):
        a=t.tensor
        slots=list(t.slots)
        for j,k in reversed(local):
            i=sum(x.axis() for x in t.slots[:j])
            a=np.tensordot(a,self.pol[k],axes=(i,0))
            q=slots[j]
            slots[j]=M.B.Slot("Xd" if q.f=="Vd" else "X",q.col,q.hat,q.label)
        return M.B.Term(slots,a,t.mom_slots,t.hat_mom,t.bilinears,t.colour,t.name,t.order)

    def contract(self,key,terms,legs,lines,assign,ext,pack):
        ext=tuple(ext)
        axis={j:k for k,j in enumerate(j for j,(f,_,_) in enumerate(ext) if M.B.HAS_AXIS[f])}
        assert len(axis)==len(self.pol)
        out=defaultdict(lambda:defaultdict(dict))
        retain=self.pol
        if pack:
            terms=tuple(self.packed_vertex(t,tuple(sorted((j,axis[k]) for (h,j),k in assign.items()
                        if h==i and ext[k][0] in ("V","Vd")))) for i,t in enumerate(terms))
            retain=tuple(self.pol[axis[k]] for k,(f,_,_) in enumerate(ext)
                         if k in axis and f not in ("V","Vd"))
            ext=tuple(("Xd" if f=="Vd" else "X" if f=="V" else f,i,c) for f,i,c in ext)
        M.B.Ring.evaluate(self,terms,legs,lines,assign,ext,out)
        accum=[0j,0j]
        for tags in out.get(key,{}).values():
            for tag,v in tags.items():
                if tag>1:continue
                for pol in retain:v=np.tensordot(v,pol,axes=(0,0))
                assert not np.ndim(v)
                accum[tag]+=complex(v)
        return accum

    def evaluate(self,terms,legs,lines,assign,ext,res):
        if len(terms)<2:return
        possible=sum(terms[v].slots[j].f=='L' for (v,j),_ in lines)
        possible+=sum((v,j) not in assign for v,t in enumerate(terms)
                      for j in (*t.mom_slots,*(k for k,_ in t.hat_mom)))
        if possible+4<2*len(lines) or all(i==0 for i,j in assign):return
        c=self.colour(terms,lines,assign,ext)
        if c is None:return
        weight=colors_for(c[1],self.probes)
        mx=int(np.max(np.abs(weight)))
        if not mx:return
        values=self.contract(c[1],terms,legs,lines,assign,ext,self.pack_enabled)
        if self.pack_enabled and self.checked_packs<8 and any(values):
            assert values==self.contract(c[1],terms,legs,lines,assign,ext,False)
            self.checked_packs+=1
        for tag,v in enumerate(values):
            z=v*SCALE
            assert z.real.is_integer() and z.imag.is_integer(),z
            self.bound+=mx*int(max(abs(z.real),abs(z.imag)))
            assert self.bound<2**62
            self.sum[tag,0]+=int(z.real)*weight
            self.sum[tag,1]+=int(z.imag)*weight


def work(group):
    (label,ch),jobs,pack=group
    _,_,mom,pol,_,_=jobs[0]
    cols=tuple(sorted({tuple(j[-1]) for j in jobs}))
    assert len(label)==2 and len(mom)==4
    assert all(np.array_equal(m,mom) and np.array_equal(p,pol) for _,_,m,p,_,_ in jobs)
    r=Shared(mom,pol,cols,pack)
    words=[]
    for src,seq,ext in (P.configs(4,ch) if ch in P.FAMILIES else R.configs(4,ch)):
        if not seq:continue
        before=r.sum.copy()
        P.typed_run(r,src,seq,ext,4)
        d=r.sum-before
        if np.any(d):
            words.append([src.name,[x.name for x in seq],d.tolist()])
    norm=SCALE*M.M.P.D.ANGULAR_SCALE
    out=[]
    for j in jobs:
        label,ch,mom,pol,w,c=j
        i=cols.index(tuple(c)); a=r.sum[:,:,i]
        zz=[S.expand(-coeff*M.dyadic(w)*(S.Integer(rr)+S.I*S.Integer(ii))/(4*norm))
            for (rr,ii),coeff in zip(a,(1,-2))]
        out.append([R.key(j),list(map(str,zz))])
    r.packed_vertex.cache_clear()
    colors_for.cache_clear()
    C.all_colors.cache_clear()
    return [label,ch,cols,out,words,r.checked_packs]

def main():
    p=ArgumentParser()
    for n in ('basis','out'):p.add_argument(n,type=Path)
    p.add_argument('--family',choices=(*P.FAMILIES,*R.FAMILIES),action='append',required=True)
    p.add_argument('--pair',action='append')
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--packed',action='store_true')
    p.add_argument('--scalar-journal',type=Path,action='append',default=[])
    a=p.parse_args()
    pts=json.loads(a.basis.read_text())['physical_rank7_probes']
    groups=defaultdict(dict)
    for c in pts:
        for j in A.E.sewings(5,c):
            label,ch,*rest=j
            if ch not in a.family or len(label)!=2 or a.pair and label not in a.pair:continue
            k=R.key(j)
            g=groups[label,ch]
            if k in g:assert A.E.exact(g[k])==A.E.exact(j)
            g[k]=j
    todo=[(k,list(js.values())) for k,js in sorted(groups.items())]
    assert todo
    sig=sha256(json.dumps([(k,list(map(A.E.exact,js))) for k,js in todo],sort_keys=True).encode()).hexdigest()
    scalar={}
    for file in a.scalar_journal:
        for line in file.read_text().splitlines():
            _,(ch,l,c,w,n,v,words)=json.loads(line)
            k=ch,l,tuple(c),w
            assert k not in scalar
            scalar[k]=v
    jn=a.out.with_suffix('.jsonl')
    bank={}
    if jn.exists():
        for h,r in map(json.loads,jn.read_text().splitlines()):
            assert h==sig and tuple(r[:2]) not in bank
            bank[tuple(r[:2])]=r
    with Pool(a.workers) as p,jn.open('a',buffering=1) as f:
        for row in p.imap_unordered(work,[(*j,a.packed) for j in todo if j[0] not in bank],chunksize=1):
            k=tuple(row[:2])
            assert k not in bank
            bank[k]=row
            f.write(json.dumps([sig,row],separators=(',',':'))+'\n')
            print(k,len(row[3]),len(row[4]),row[5],flush=True)
    checks=0
    for row in bank.values():
        for k,v in row[3]:
            ch,l,c,w=k
            k=ch,l,tuple(c),w
            if k in scalar:
                assert v==scalar[k],(k,v,scalar[k])
                checks+=2
    a.out.write_text(json.dumps({'scope':'Only the selected nonlinear exterior UV pair sewings, not physical Ward totals.',
        'angular_dyadic_scale':SCALE,'scalar_replay_coordinate_comparisons':checks,
        'rows':[bank[k] for k in sorted(bank)]},indent=1)+'\n')
    print('checked scalar coordinates:',checks,flush=True)
if __name__=='__main__':main()
