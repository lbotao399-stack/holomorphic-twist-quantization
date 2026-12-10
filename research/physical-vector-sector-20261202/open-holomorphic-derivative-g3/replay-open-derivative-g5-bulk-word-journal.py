#!/usr/bin/env python3
"""Checkpoint ordinary bulk Wick words before combining their Laurent amplitudes."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import permutations, product
from multiprocessing import Pool
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
E=SourceFileLoader("endpoint_g5",str(H/"replay-open-derivative-g5-ordinary-bulk-sewings.py")).load_module()
A=E.A
J=A.J
Z=S.S.Zero
PACKETS=[]
WORDS=[]
FAST=False

def prepare():
    def weight(ck,c):
        return E.OLD_WEIGHT(ck,c) if len(c)<=6 else E.C.R.V.R.col(ck,c)
    A.J.C.weight=weight
    E.W.install()
    A.F.reduce=E.W.F.reduce

class PrefixBulk(A.Bulk):
    def run(self,src,seq,ext,order=4):
        # Equivalent paths and external assignments, avoiding permutations
        # between species and pruning impossible colored tensor work early.
        types=tuple(sorted({f for f,*_ in ext}))
        ix={f:i for i,f in enumerate(types)}
        labels=tuple(tuple(k for k,(f,*_) in enumerate(ext) if f==t) for t in types)
        final=tuple(map(len,labels))
        assignments=tuple(product(*(tuple(permutations(x)) for x in labels)))
        budget=order-sum(v.order for v in seq)
        def options(v):
            for t in v.terms:
                if t.order>budget:continue
                for a,b in permutations(range(len(t.slots)),2):
                    q=tuple((j,s) for j,s in enumerate(t.slots) if j not in (a,b))
                    if any(s.hat or s.f not in ix for _,s in q):continue
                    leave=tuple((j,ix[s.f]) for j,s in q)
                    counts=tuple(sum(i==j for _,i in leave) for j in range(len(types)))
                    if all(a<=b for a,b in zip(counts,final)):yield t,a,b,leave,counts
        pieces=tuple(tuple(options(v)) for v in seq)
        n=len(pieces)+1
        out=defaultdict(lambda:defaultdict(dict))
        def visit(ts,legs,lines,ext_slots,counts,degree,last):
            j=len(ts)
            if j==n:
                if counts!=final or degree!=budget or not A.B.can_line(last,ts[0].slots[legs[0][1]]):return
                edges=lines+(((n-1,legs[-1][1]),(0,legs[0][1])),)
                for axes in assignments:
                    it=tuple(map(iter,axes))
                    assign={(a,b):next(it[i]) for a,b,i in ext_slots}
                    self.evaluate(ts,legs,edges,assign,ext,out)
                return
            parent=legs[-1][0 if j==1 else 1]
            for t,a,b,q,inc in pieces[j-1]:
                if degree+t.order>budget or not A.B.can_line(last,t.slots[a]):continue
                ns=tuple(a+b for a,b in zip(inc,counts))
                if any(a>b for a,b in zip(ns,final)):continue
                visit(ts+(t,),legs+((a,b),),lines+(((j-1,parent),(j,a)),),
                      ext_slots+tuple((j,k,i) for k,i in q),ns,degree+t.order,t.slots[b])
        for t,a,b,q,c in options(src):
            visit((t,),((a,b),),(),tuple((0,k,i) for k,i in q),c,t.order,t.slots[a])
        return out

def task(key):
    i,j=key
    _,ch,s,(mom,pol,ext,cs,w)=PACKETS[i]
    label,src,seq,rot=WORDS[i][j]
    deg=sum(v.order for v in seq)
    engine=PrefixBulk if FAST else A.Bulk
    a=engine(mom,pol,ext,cs,False)
    l=engine(mom,pol,ext,cs,True)
    for obj in a,l:obj.run(src,seq,ext,order=deg)
    stats=[a.sites,l.sites,a.check+l.check]
    fac=w*rot
    rowa=[[r,[[e,h,t,str(fac*J.dyadic(z))] for (e,h,t),z in sorted(q.items()) if z]]
          for r,q in sorted(a.rows.items()) if any(q.values())]
    rowl=[[r,[[t,str(fac*J.dyadic(z)*(1 if t==0 else -2)/J.M.P.D.ANGULAR_SCALE)] for t,z in sorted(q.items()) if z]]
          for r,q in sorted(l.rows.items()) if any(q.values())]
    return [i,j,[label,src.name,[v.name for v in seq],stats],rowa,rowl]

def finish(i,rows):
    ar=defaultdict(lambda:defaultdict(lambda:Z));lo=defaultdict(lambda:[Z,Z]);records=[]
    for j,r in enumerate(rows):
        k,n,stats,raw,uv=r
        assert k==i and n==j
        if any(stats[-1][:2]):records.append(stats)
        for path,pol in raw:
            path=tuple(map(tuple,path))
            for e,h,t,z in pol:ar[path][tuple(e),h,t]+=S.sympify(z)
        for path,pol in uv:
            path=tuple(map(tuple,path))
            for t,z in pol:lo[path][t]+=S.sympify(z)
    q=A.reduce_bulk_rows(PACKETS[i],ar,lo,records)
    q["bulk_valence"]=PACKETS[i][0]
    return q

def main():
    global FAST
    p=ArgumentParser()
    p.add_argument("out",type=Path)
    p.add_argument("--journal",type=Path,required=True)
    p.add_argument("--valence",default=5,type=int,choices=(2,3,4,5))
    p.add_argument("--spectators",nargs="+")
    p.add_argument("--channels",nargs="+",choices=("Euler","rigid"))
    p.add_argument("--workers",type=int,default=2)
    p.add_argument("--reference",type=Path)
    p.add_argument("--fast",action="store_true")
    q=p.parse_args()
    FAST=q.fast
    for x in E.jobs(5,q.valence):
        if ((not q.spectators or x[2] in q.spectators)
                and (not q.channels or x[1] in q.channels)):
            PACKETS.append(x);WORDS.append(tuple(E.candidate_configs(x[0],x[1])))
    assert PACKETS and all(WORDS)
    wf=lambda v:[v[0],v[1].name,[w.name for w in v[2]],str(v[3])]
    sig=sha256(json.dumps([[E.setup(x),[wf(v) for v in y]] for x,y in zip(PACKETS,WORDS)],sort_keys=True).encode()).hexdigest()
    seen={}
    if q.journal.exists():
        for line in q.journal.read_text().splitlines():
            h,r=json.loads(line); i,k=r[:2]
            assert h==sig and (i,k) not in seen and 0<=i<len(WORDS) and 0<=k<len(WORDS[i])
            seen[i,k]=r
    todo=[(i,k) for i,x in enumerate(WORDS) for k in range(len(x)) if (i,k) not in seen]
    todo.sort(key=lambda t:(t[0],len(WORDS[t[0]][t[1]][2]),t[1]))
    print("Completed words",len(seen),"pending",len(todo),"tree packets",
          [(j[1],j[2],len(s)) for j,s in zip(PACKETS,WORDS)],flush=True)
    prepare()
    pockets=q.out.with_suffix(".packets.jsonl")
    done={}
    if pockets.exists():
        for line in pockets.read_text().splitlines():
            h,k,r=json.loads(line)
            assert h==sig and k not in done and all((k,i) in seen for i in range(len(WORDS[k])))
            done[k]=r
    def checkpoint(i,stream):
        if i not in done and all((i,k) in seen for k in range(len(WORDS[i]))):
            v=json.loads(json.dumps(finish(i,[seen[i,k] for k in range(len(WORDS[i]))])))
            done[i]=v
            stream.write(json.dumps([sig,i,v],separators=(",",":"))+"\n")
            print("Packet",i,v["spectator"],v["which"],v["total"][0],v["total"][2],len(v["routes"]),flush=True)
    with pockets.open("a",buffering=1) as cs,q.journal.open("a",buffering=1) as stream:
        for i in range(len(PACKETS)):checkpoint(i,cs)
        if todo:
            with Pool(q.workers) as pool:
                for r in pool.imap_unordered(task,todo,chunksize=1):
                    i,k=r[:2]
                    stream.write(json.dumps([sig,r],separators=(",",":"))+"\n")
                    seen[i,k]=r
                    print("Word",i,k,r[2][-1],len(r[3]),flush=True)
                    checkpoint(i,cs)
    out=sorted(done.values(),key=lambda r:(r["bulk_valence"],r["which"],r["spectator"],r["colors"]))
    assert len(out)==len(PACKETS)
    if q.reference:
        re=json.loads(q.reference.read_text())["rows"]
        tag=lambda r:(r["bulk_valence"],r["which"],r["spectator"],tuple(r["colors"]))
        d={tag(r):r for r in re}
        for r in out:assert r==d[tag(r)],(tag(r),r["total"],d[tag(r)]["total"])
        print("Exact archived packet match",len(out),flush=True)
    ss=[str(S.expand(sum(S.sympify(r["total"][i]) for r in out))) for i in range(3)]
    q.out.write_text(json.dumps({"rows":out,"sum":ss},separators=(",",":"))+"\n")

if __name__=="__main__":main()
