#!/usr/bin/env python3
"""Exact local and raw Wick receipts for the order-five outgoing partners."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import chain
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path
import json

H=Path(__file__).resolve().parent
C=SourceFileLoader("g5_outgoing_census",str(H/"census-open-derivative-g5-ordinary-outgoing.py")).load_module()
J=C.R.J
S=C.S

def uv_guard(engine):
    # Only the angular UV pass is pruned. The independently evaluated raw
    # polynomial below still includes every term and every evanescent factor.
    original=engine.evaluate
    def evaluate(terms,legs,lines,assign,ext,res):
        degree=sum(terms[i].slots[a].f=="L" for (i,a),_ in lines)
        degree+=sum((i,a) not in assign for i,t in enumerate(terms)
                    for a in (*t.mom_slots,*(q[0] for q in t.hat_mom)))
        if degree>=2*len(lines)-4:
            original(terms,legs,lines,assign,ext,res)
        elif len(terms)>=2:
            # This bookkeeping is informational; the previous count included
            # a color/site filter. Keep the default mode unchanged in replays.
            engine.uv_degree_skipped=getattr(engine,"uv_degree_skipped",0)+1
    engine.evaluate=evaluate

def worker(job):

    family,g,flip,word,p,n,fast,m,k,*opts=job
    tool=C.R if family=="rigid" else C.G
    vs,t=C.vertices_and_source(family)
    src=J.B.Vertex(t.name,[x for x in t.terms if x.order==p and len(x.slots)==n],0)
    seq=tuple(vs[z] for z in word)
    mom,pol,c=C.settings(g,flip)
    ext=[("L" if i==0 else "V",i,l) for i,l in enumerate("CDEFG"[:g])]
    raw,uv=tool.R(mom,pol,c,False),tool.R(mom,pol,c,True)
    if opts and opts[0]:uv_guard(uv)
    if fast:
        path=H/"shard-open-derivative-g5-gaugino-antifield.py"
        prefix=SourceFileLoader("linear_prefix",str(path)).load_module().PrefixBarred.run
        for engine in (raw,uv):
            engine.exterior_partition=(m,k)
            prefix(engine,src,seq,ext,order=g)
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
    return k,[word,p,n,raw.sites,uv.sites,raw.checks+uv.checks,rows]

def merge(rs,family):
    if len(rs)==1:return rs[0]
    header=lambda r:(tuple(r[0]),r[1],r[2])
    h=header(rs[0])
    assert all(header(r)==h for r in rs)
    def poly():return defaultdict(lambda:S.QQ_I.zero)
    out=defaultdict(lambda:(poly(),[S.QQ_I.zero,S.QQ_I.zero],poly()))
    for r in rs:
        for raw,terms,p,v,*soft in r[6]:
            k=tuple(map(tuple,raw))
            b,l,e=out[k]
            for x,z in terms:b[tuple(x)]+=S.QQ_I.from_sympy(S.sympify(z))
            l[0]+=S.QQ_I.from_sympy(S.sympify(p));l[1]+=S.QQ_I.from_sympy(S.sympify(v))
            if soft:
                assert family=="gauge" and len(soft)==1
                for x,z in soft[0]:e[tuple(x)]+=S.QQ_I.from_sympy(S.sympify(z))
    def dump(a):return [[k,str(S.QQ_I.to_sympy(v))] for k,v in sorted(a.items()) if v]
    rows=[]
    for k,(b,l,e) in sorted(out.items()):
        B,E=dump(b),dump(e)
        if B or any(l) or E:
            rows.append([k,B,*[str(S.QQ_I.to_sympy(x)) for x in l],*([E] if family=="gauge" else [])])
    return [*h,*map(sum,zip(*(r[3:6] for r in rs))),rows]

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
    ap.add_argument("--angular-degree-guard",action="store_true")
    ap.add_argument('--parts',type=int,choices=(1,2,4),default=1)
    ap.add_argument('--verify-partition',type=int,help='Recompute N evenly spaced banked words; do not modify the main journal')
    ap.add_argument('--colors',type=int,nargs=7,required=True,
                    help='Two operator colors followed by the five exterior colors.')
    a=ap.parse_args()
    assert a.g==5 and not a.flip and not a.archive
    assert all(1<=q<=3 for q in a.colors) and a.colors[0]!=a.colors[1]
    saved=C.settings
    def settings(g,flip):
        assert g==5 and not flip
        mom,pol,_=saved(g,flip)
        return mom,pol,tuple(a.colors)
    C.settings=settings
    assert a.parts==1 or a.fast
    assert not a.angular_degree_guard or (a.family=='gauge' and not a.archive and not a.verify_partition)
    vs,src=C.vertices_and_source(a.family)
    candidates=list(C.jobs(a.g,a.family))
    selected=[(a.family,a.g,a.flip,*q) for q in candidates if len(q[0])+1 in a.counts
              and C.species_paths(vs,src,*q,a.g,int(a.family=="gauge"))]
    assert selected
    sig=sha256(repr(("all-exterior-colors-pinned-input-v2",tuple(a.colors),selected)).encode()).hexdigest()
    j=a.out.with_suffix(".jsonl")
    key=lambda q:(tuple(q[0]),q[1],q[2])
    got={}
    if j.exists():
        for line in j.read_text().splitlines():
            h,row=json.loads(line)
            assert h==sig and key(row) not in got
            got[key(row)]=row
    selected_by={q[3:]:q for q in selected}
    todo=[q for q in selected if q[3:] not in got]
    verify=a.verify_partition is not None
    if verify:
        ids=sorted(got)
        assert len(ids)>=a.verify_partition>=2
        todo=[selected_by[ids[i*(len(ids)-1)//(a.verify_partition-1)]] for i in range(a.verify_partition)]
    if todo:
        ps=sha256(repr((sig,a.parts,'first-vector-partition-v1')).encode()).hexdigest()
        frag=j.with_suffix(f'.parts-{a.parts}.jsonl')
        bank={}
        if a.parts>1 and frag.exists() and not verify:
            for line in frag.read_text().splitlines():
                h,k,r=json.loads(line)
                z=key(r),k
                assert h==ps and z not in bank and key(r) in selected_by
                bank[z]=r
        pending=[(*q,a.fast,a.parts,k,a.angular_degree_guard) for q in todo for k in range(a.parts) if (q[3:],k) not in bank]
        awaited={q[3:] for q in todo}
        with Pool(a.workers) as pool,j.open("a",buffering=1) as fh:
            ff=frag.open('a',buffering=1) if a.parts>1 and not verify else None
            try:
                def finish(v):
                    if v not in awaited or any((v,k) not in bank for k in range(a.parts)):return
                    row=merge([bank[v,k] for k in range(a.parts)],a.family)
                    rr=json.dumps(row)
                    if verify:
                        old=got[v]; new=json.loads(rr)
                        assert new[:5]==old[:5] and new[6:]==old[6:] and new[5]>=old[5],(v,row[3:6],old[3:6])
                    else:
                        got[v]=json.loads(rr)
                        fh.write("["+json.dumps(sig)+","+rr+"]\n")
                    awaited.remove(v)
                    print("verified partition" if verify else "outgoing",a.family,a.g,*row[:6],len(row[6]),flush=True)
                for key_ in tuple(awaited):finish(key_)
                for k,row in pool.imap_unordered(worker,pending,chunksize=1):
                    v=key(row)
                    assert v in awaited and (v,k) not in bank
                    bank[v,k]=row
                    if ff:
                        ff.write(json.dumps([ps,k,row],separators=(',',':'))+'\n')
                        print("outgoing fragment",a.family,*v,k,row[3],flush=True)
                    finish(v)
            finally:
                if ff:ff.close()
            assert not awaited
    if verify:return
    if a.archive:
        old={key(row):row for _,row in map(json.loads,a.archive.read_text().splitlines()) if len(row[0])+1 in a.counts}
        for k,row in got.items():
            assert json.dumps(row[3:])==json.dumps(old[k][3:]),k
        assert all(not any(old[k][3:6]) and not old[k][6] for k in old.keys()-got.keys())
    out=[got[k] for k in sorted(got)]
    a.out.write_text(json.dumps({"order":a.g,"family":a.family,"flip":a.flip,"signature":sig,"physical_colors":a.colors,"rows":out},indent=1)+"\n")
    print(len(out),sum(len(r[6]) for r in out),sum(r[5] for r in out),flush=True)

if __name__=="__main__":main()
