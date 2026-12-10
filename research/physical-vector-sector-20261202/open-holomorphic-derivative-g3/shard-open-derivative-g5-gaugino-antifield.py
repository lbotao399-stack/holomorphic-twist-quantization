#!/usr/bin/env python3
"""Persist exact linear source-term fragments of the longest incoming Wick words."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import permutations
from importlib.machinery import SourceFileLoader
from multiprocessing import Pool
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
A=SourceFileLoader("whole_word",str(H/"replay-open-derivative-g5-ordinary-gaugino-antifield.py")).load_module()
V,G=A.V,A.G

def source(j):
    g,f,p,w,m=j
    ch,kind=f.split("/")
    s=V.W.G.P.F.relative_sources(ch=="source-minus")[kind]
    return s.name,tuple(t for t in s.terms if t.order==p and len(t.slots)==p+2)

class PrefixBarred(A.Barred):
    def run(self,src,seq,ext,order=4):
        # Derive the same oriented contractions without building the full
        # Cartesian product of vertex terms before pruning internal lines.
        B=G.B
        ordinary=sum(v.order for v in seq)
        budget=order-ordinary
        n=len(seq)+1
        ext=tuple(ext)
        first=ext[0][0]
        assert first in ("D","L") and [f for f,*_ in ext]==[first]+["V"]*(len(ext)-1)
        def choices(vertex):
            for t in vertex.terms:
                for a,b in permutations(range(len(t.slots)),2):
                    q=tuple((k,v.f) for k,v in enumerate(t.slots) if k not in (a,b))
                    if any(t.slots[k].hat or f not in (first,"V") for k,f in q):continue
                    d=sum(f==first for k,f in q)
                    if d<=1:yield t,a,b,q,d
        vertices=tuple(tuple(choices(v)) for v in seq)
        res=defaultdict(lambda:defaultdict(dict))
        m,k=getattr(self,"exterior_partition",(1,0))
        assert m>=1 and 0<=k<m
        exterior_vectors=tuple(q for q in permutations(range(1,len(ext))) if (q[0]-1)%m==k)
        def visit(ts,path,links,ex,ds,term_order,tail):
            i=len(ts)
            if i==n:
                if ds!=1 or term_order!=budget or len(ex)!=len(ext):return
                if not B.can_line(tail,ts[0].slots[path[0][1]]):return
                lines=links+(((n-1,path[-1][1]),(0,path[0][1])),)
                positions=tuple((j,k) for j,k,f in ex)
                for weights in exterior_vectors:
                    v=iter(weights)
                    assignment={ij:0 if f==first else next(v) for ij,(*_,f) in zip(positions,ex)}
                    self.evaluate(ts,path,lines,assignment,ext,res)
                return
            prev=path[-1][0 if i==1 else 1]
            for t,a,b,q,d in vertices[i-1]:
                if ds+d>1 or len(ex)+len(q)>len(ext) or term_order+t.order>budget:continue
                if not B.can_line(tail,t.slots[a]):continue
                visit(ts+(t,),path+((a,b),),links+(((i-1,prev),(i,a)),),
                      ex+tuple((i,k,f) for k,f in q),ds+d,term_order+t.order,t.slots[b])
        for t,a,b,q,d in choices(src):
            visit((t,),((a,b),),(),tuple((0,k,f) for k,f in q),d,t.order,t.slots[a])
        return res

def work(k):
    j,i,fast,parts,part=k
    g,f,p,w,m=j
    assert m=="raw" and g==5
    ch,kind=f.split("/")
    mom,pol,colors=V.R.settings(g)
    spin=0 if ch=="rigid-plus" else 1
    factor=G.A.euler(mom,pol[0])[spin]
    ext=tuple(("D" if q==0 else "V",q,"CDEFG"[q]) for q in range(g))
    name,ts=source(j)
    src=G.B.Vertex(name,[ts[i]],0)
    m=V.W.G.P.F.R.R
    vs={"c":m.g3,"q":m.g4,"r":G.A.U.jrigid(spin)}
    ring=(PrefixBarred if fast else A.Barred)(mom,pol,colors,False,factor)
    ring.exterior_partition=(parts,part)
    ring.run(src,tuple(vs[z] for z in w),ext,g)
    F=V.R.M.R.dyadic
    rows=[[r,[[e,h,t,str(F(z))] for (e,h,t),z in sorted(p.items()) if z]]
          for r,p in sorted(ring.rows.items()) if any(p.values())]
    ring.color_key.cache_clear()
    return [j,i,part,ring.counts,rows]

def accumulate(by):
    val=defaultdict(lambda:defaultdict(lambda:S.QQ_I.zero))
    n=0
    for c,rs in by:
        n+=c
        for r,values in rs:
            for e,h,k,z in values:val[tuple(map(tuple,r))][tuple(e),h,k]+=S.QQ_I.from_sympy(S.sympify(z))
    rows=[[r,[[e,h,k,str(S.QQ_I.to_sympy(z))] for (e,h,k),z in sorted(p.items()) if z]]
          for r,p in sorted(val.items()) if any(p.values())]
    return n,rows

def merge(j,by):
    assert len(by)==len(source(j)[1]) and all(i==r[1] for i,r in enumerate(by))
    return [*j,*accumulate((r[2],r[3]) for r in by)]

def main():
    p=ArgumentParser()
    p.add_argument("whole",type=Path)
    p.add_argument("fragments",type=Path)
    p.add_argument("--family",nargs="+")
    p.add_argument("--word",nargs="+")
    p.add_argument("--power",type=int)
    p.add_argument("--top",action="store_true")
    p.add_argument("--recheck",action="store_true")
    p.add_argument("--fast",action="store_true",help="Prune partial Wick paths before tensor contractions")
    p.add_argument("--workers",type=int,default=3)
    p.add_argument("--parts",type=int,choices=(1,2,4),default=1,
                   help="Persist disjoint assignments of the first vector leg inside a source term")
    a=p.parse_args()
    assert a.parts==1 or a.fast
    todo=A.jobs(5,a.top)
    sig=sha256(repr(todo).encode()).hexdigest()
    whole={}
    if a.whole.exists():
        for line in a.whole.read_text().splitlines():
            h,r=json.loads(line)
            j=tuple(r[:5])
            assert h==sig and j in todo and j not in whole
            whole[j]=r
    selected=[j for j in todo if (not a.family or j[1] in a.family)
              and (not a.word or j[3] in a.word) and (a.power is None or j[2]==a.power)]
    assert selected
    nfrag={j:len(source(j)[1]) for j in selected}
    sig2=sha256(repr((selected,tuple(nfrag.items()),"literal-wick-source-term-v1")).encode()).hexdigest()
    shard={}
    if a.fragments.exists():
        for line in a.fragments.read_text().splitlines():
            h,r=json.loads(line)
            j,i=tuple(r[0]),r[1]
            assert h==sig2 and j in nfrag and 0<=i<nfrag[j] and (j,i) not in shard
            shard[j,i]=r
    needed=[j for j in selected if a.recheck or j not in whole]
    if a.recheck:assert set(needed)<=whole.keys()
    bits=[(j,i) for j in needed for i in range(nfrag[j]) if (j,i) not in shard]
    partial={}
    part_path=a.fragments.with_suffix(f".parts-{a.parts}.jsonl")
    sig3=sha256(repr((sig2,a.parts,"first-vector-replay-v1")).encode()).hexdigest()
    if a.parts>1 and part_path.exists():
        for line in part_path.read_text().splitlines():
            h,r=json.loads(line)
            j,i,q=tuple(r[0]),r[1],r[2]
            assert h==sig3 and j in nfrag and 0<=i<nfrag[j] and 0<=q<a.parts
            assert (j,i,q) not in partial
            partial[j,i,q]=r
    todo_parts=[(j,i,a.fast,a.parts,q) for j,i in bits for q in range(a.parts) if (j,i,q) not in partial]
    print("Source fragments",len(bits),"pending for",len(needed),"words;",len(todo_parts),"subparts pending",flush=True)
    def done(j,out):
        if j not in needed or any((j,i) not in shard for i in range(nfrag[j])):return
        row=merge(j,[shard[j,i] for i in range(nfrag[j])])
        rr=json.dumps(row,separators=(",",":"))
        if j in whole:
            assert json.loads(rr)==whole[j],(j,len(row[-1]),len(whole[j][-1]))
        else:
            assert not a.recheck
            out.write("["+json.dumps(sig)+","+rr+"]\n")
            whole[j]=json.loads(rr)
        needed.remove(j)
        print("Whole Wick word",*j,row[5],len(row[6]),flush=True)
    with a.whole.open("a",buffering=1) as f,a.fragments.open("a",buffering=1) as z:
        def finish_fragment(j,i):
            if (j,i) in shard:return
            if any((j,i,q) not in partial for q in range(a.parts)):return
            c,rs=accumulate((partial[j,i,q][3],partial[j,i,q][4]) for q in range(a.parts))
            rr=json.dumps([j,i,c,rs],separators=(",",":"))
            z.write("["+json.dumps(sig2)+","+rr+"]\n")
            shard[j,i]=json.loads(rr)
            print(*j[1:4],"source term",i,c,flush=True)
            done(j,f)
        for j in needed[:]:done(j,f)
        for j,i in bits:finish_fragment(j,i)
        if todo_parts:
            zparts=part_path.open("a",buffering=1) if a.parts>1 else None
            try:
                with Pool(a.workers) as workers:
                    for row in workers.imap_unordered(work,todo_parts,chunksize=1):
                        j,i,q=tuple(row[0]),row[1],row[2]
                        rr=json.dumps(row,separators=(",",":"))
                        assert (j,i,q) not in partial
                        partial[j,i,q]=json.loads(rr)
                        if zparts:
                            zparts.write("["+json.dumps(sig3)+","+rr+"]\n")
                            print(*j[1:4],"source term",i,"subpart",q,row[3],flush=True)
                        finish_fragment(j,i)
            finally:
                if zparts:zparts.close()
    assert not needed

if __name__=="__main__":main()
