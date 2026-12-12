#!/usr/bin/env python3
"""Bound the bare ultraviolet degree of every sewn bulk loop before color or kinematics."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import permutations, product
from pathlib import Path
import json

H=Path(__file__).resolve().parent
G=SourceFileLoader('bulk_sewings',str(H/'replay-open-derivative-g5-ordinary-bulk-sewings.py')).load_module()
B=G.A.B

@lru_cache(None)
def choices(vertex,fields):
    out=Counter()
    for t in vertex.terms:
        if t.order:continue
        for a,b in permutations(range(len(t.slots)),2):
            tails=[s for k,s in enumerate(t.slots) if k not in (a,b)]
            if any(s.hat or s.f not in fields for s in tails):continue
            ext=tuple(sum(s.f==f for s in tails) for f in fields)
            deriv=sum(k in (a,b) for k in t.mom_slots)+sum(k in (a,b) for k,_ in t.hat_mom)
            out[t.slots[a],t.slots[b],ext,deriv]+=1
    return tuple(out.items())

def paths(src, seq, ext):
    d=Counter(ext)
    fields=tuple(sorted(d)); budget=tuple(d[f] for f in fields)
    def add(x,y):return tuple(a+b for a,b in zip(x,y))
    loop=len(seq)+1
    found=Counter()
    for (first,final,n,k),multiplicity in choices(src,fields):
        live={(first,n,k):multiplicity}
        for v in seq:
            new=defaultdict(int)
            for (a,b,c,j),m in choices(v,fields):
                for (last,e,h),w in live.items():
                    p=add(c,e)
                    if all(x<=y for x,y in zip(p,budget)) and B.can_line(last,a):
                        new[b,p,h+j+int(last.f=='L')]+=m*w
            live=new
            if not live:break
        for (last,e,h),w in live.items():
            if e==budget and B.can_line(last,final):
                found[h+int(last.f=='L')+4-2*loop]+=w
    return dict(sorted(found.items()))

def exhaustive(src,seq,ext):
    fields=tuple(sorted(set(ext))); budget=tuple(ext.count(f) for f in fields)
    acc=Counter()
    for ((first,final,n,k),w),*rs in product(*(choices(v,fields) for v in (src,*seq))):
        last=first
        n=list(n)
        for (q,r,e,d),m in rs:
            if not B.can_line(last,q):break
            k+=d+int(last.f=='L')
            last=r
            n=[i+j for i,j in zip(n,e)]
            w*=m
        else:
            if tuple(n)==budget and B.can_line(last,final):
                acc[k+int(last.f=='L')+4-2*(len(seq)+1)]+=w
    return dict(sorted(acc.items()))

def main():
    parser=ArgumentParser()
    parser.add_argument('out',type=Path)
    a=parser.parse_args()
    data=[]
    maxima={}
    checks=0
    degree_by_vertex={}
    # Doubled engineering dimensions; ghost and antighost are asymmetric.
    dims={"V":2,"L":3,"c":0,"cb":4,"Vd":6}
    for n in (2,3,4,5):
        for ch in ('Euler','rigid'):
            fields=('L','L') if ch=='Euler' else ('Vd','L')
            fields+=('V',)*(n-2)
            words=[]
            for label,root,seq,w in G.configs(n,ch):
                vertices=(root,*seq)
                for v in vertices:
                    if v not in degree_by_vertex:
                        degree_by_vertex[v]=sorted({sum(dims[s.f] for s in t.slots)
                              +2*(len(t.mom_slots)+len(t.hat_mom)) for t in v.terms if t.order==0})
                        assert degree_by_vertex[v]==[9 if v.name=="mix" else 8],v.name
                assert sum(v.name=="mix" for v in vertices)==int(ch=="rigid")
                assert 8+int(ch=="rigid")-sum(dims[f] for f in fields)==2*((3 if ch=="Euler" else 2)-n)
                result=paths(root,seq,fields)
                assert bool(result)==G.permitted(root,seq,fields),(n,ch,label,root.name)
                # Independent exhaustive Cartesian term replay on the shorter words.
                if len(seq)<=2:
                    assert result==exhaustive(root,seq,fields),(n,ch,label,root.name)
                    checks+=1
                if result:words.append([label,root.name,[v.name for v in seq],result])
            top=max(d for *_,row in words for d in row)
            # Expected from maximal degree of the actual permitted Feynman rules.
            assert top==(3 if ch=='Euler' else 2)-n,(n,ch,top)
            maxima[f'{n}/{ch}']=top
            data.append([n,ch,list(fields),words])
    by_name={}
    for v,ds in degree_by_vertex.items():
        if v.name in by_name:assert by_name[v.name]==ds
        by_name[v.name]=ds
    j={'doubled_vertex_dimensions_excluding_constant_supersymmetry_ghost':by_name,'scope':'The angular UV pole and explicit local hatted finite residue can only come from degree zero or above. This is a UV bound, not an absence of finite barred integrals or an IR claim.',
       'maximal_superficial_loop_degrees':maxima,'cartesian_short_word_checks':checks,
       'live_word_count':sum(len(z[-1]) for z in data),'typed_words_and_degree_histograms':data}
    a.out.write_text(json.dumps(j,indent=1)+'\n')
    print(maxima,checks,j['live_word_count'],flush=True)
if __name__=='__main__':main()
