#!/usr/bin/env python3
"""Exact local and raw Wick receipts for the order-five outgoing partners."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import chain
from multiprocessing import Pool
from pathlib import Path
import json

H=Path(__file__).resolve().parent
C=SourceFileLoader("g5_outgoing_census",str(H/"census-open-derivative-g5-ordinary-outgoing.py")).load_module()
J=C.R.J
S=C.S

def worker(job):
    family,g,flip,word,p,n,fast=job
    tool=C.R if family=="rigid" else C.G
    vs,t=C.vertices_and_source(family)
    src=J.B.Vertex(t.name,[x for x in t.terms if x.order==p and len(x.slots)==n],0)
    seq=tuple(vs[z] for z in word)
    mom,pol,c=C.settings(g,flip)
    ext=[("L" if i==0 else "V",i,l) for i,l in enumerate("CDEFG"[:g])]
    raw,uv=tool.R(mom,pol,c,False),tool.R(mom,pol,c,True)
    if fast:
        path=H/"shard-open-derivative-g5-gaugino-antifield.py"
        prefix=SourceFileLoader("linear_prefix",str(path)).load_module().PrefixBarred.run
        for engine in (raw,uv):prefix(engine,src,seq,ext,order=g)
    else:
        for engine in (raw,uv):engine.run(src,seq,ext,order=g)
    rows=[]
    for r in sorted(raw.rows.keys()|uv.rows.keys()):
        coeff={k:J.dyadic(z) for k,z in raw.rows[r].items() if z}
        assert all(not h for (e,h,t) in coeff if t==0),(job,r)
        local=J.simplex_local(r,coeff)
        angular=[J.dyadic(uv.rows[r][t])*(1 if t==0 else -2)/J.M.P.D.ANGULAR_SCALE for t in (0,1)]
        assert local==angular,(job,r,local,angular)
        terms=[[e,str(z)] for (e,h,t),z in sorted(coeff.items()) if t==0]
        soft=[[e,str(z)] for (e,h,t),z in sorted(coeff.items()) if t==1 and h==0] if family=="gauge" else []
        if terms or any(local) or soft:
            rows.append([r,terms,*map(str,local),*([soft] if family=="gauge" else [])])
    return [word,p,n,raw.sites,uv.sites,raw.checks+uv.checks,rows]

def main():
    ap=ArgumentParser()
    ap.add_argument("out",type=Path)
    ap.add_argument("--g",type=int,choices=(3,4,5),default=5)
    ap.add_argument("--family",choices=("rigid","gauge"),required=True)
    ap.add_argument("--counts",nargs="+",type=int,default=range(2,7))
    ap.add_argument("--flip",action="store_true")
    ap.add_argument("--workers",type=int,default=2)
    ap.add_argument("--archive",type=Path)
    ap.add_argument("--fast",action="store_true")
    a=ap.parse_args()
    vs,src=C.vertices_and_source(a.family)
    candidates=list(C.jobs(a.g,a.family))
    selected=[(a.family,a.g,a.flip,*q) for q in candidates if len(q[0])+1 in a.counts
              and C.species_paths(vs,src,*q,a.g,int(a.family=="gauge"))]
    assert selected
    sig=sha256(repr(selected).encode()).hexdigest()
    j=a.out.with_suffix(".jsonl")
    key=lambda q:(tuple(q[0]),q[1],q[2])
    got={}
    if j.exists():
        for line in j.read_text().splitlines():
            h,row=json.loads(line)
            assert h==sig and key(row) not in got
            got[key(row)]=row
    todo=[(*q,a.fast) for q in selected if q[3:] not in got]
    if todo:
        with Pool(a.workers) as pool,j.open("a",buffering=1) as fh:
            for row in pool.imap_unordered(worker,todo):
                k=key(row)
                got[k]=row
                fh.write(json.dumps([sig,row])+"\n")
                print("outgoing",a.family,a.g,*row[:6],len(row[6]),flush=True)
    if a.archive:
        old={key(row):row for _,row in map(json.loads,a.archive.read_text().splitlines()) if len(row[0])+1 in a.counts}
        for k,row in got.items():
            assert json.dumps(row[3:])==json.dumps(old[k][3:]),k
        assert all(not any(old[k][3:6]) and not old[k][6] for k in old.keys()-got.keys())
    out=[got[k] for k in sorted(got)]
    a.out.write_text(json.dumps({"order":a.g,"family":a.family,"flip":a.flip,"signature":sig,"rows":out},indent=1)+"\n")
    print(len(out),sum(len(r[6]) for r in out),sum(r[5] for r in out),flush=True)

if __name__=="__main__":main()
