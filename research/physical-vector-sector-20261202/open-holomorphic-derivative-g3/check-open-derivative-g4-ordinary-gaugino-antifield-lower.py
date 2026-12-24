#!/usr/bin/env python3
"""Reduce the incoming antifield families and check against earlier explicit amplitudes."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
from multiprocessing import Pool
import argparse,hashlib,json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
C=load("check-open-derivative-g4-ordinary-vector-lower")
P=load("replay-open-derivative-g4-ordinary-gaugino-antifield-lower")
ZERO=S.S.Zero

def assemble(path):
    groups=[]
    numerators=defaultdict(lambda:defaultdict(lambda:ZERO))
    local_packets=defaultdict(lambda:[ZERO,ZERO])
    for (kind,s,w),(raw,uv,sites,hatsites) in sorted(C.load_raw(path).items()):
        channel,part=kind.split("/")
        group=[ZERO,ZERO]
        for rt in sorted(raw.keys()|uv.keys()):
            terms={gen:z for gen,z in raw[rt].items() if z}
            p,h=C.local(rt,terms)
            assert (p,h)==tuple(map(S.expand,uv[rt])),(kind,s,w,rt,p,h,uv[rt])
            key=channel,rt
            for (e,hr,tag),z in terms.items():
                if tag==0:
                    assert hr==0
                    numerators[key][e]+=z
            group[0]+=p
            group[1]+=h
            local_packets[key][0]+=p
            local_packets[key][1]+=h
        groups.append({"channel":channel,"kind":part,"source_order":s,"ordinary_word":w,
                       "routes":len(raw),"colored_wick_sites":sites,
                       "colored_local_sites":hatsites,
                       "pole":str(S.expand(group[0])),"hat":str(S.expand(group[1]))})
        print("local",kind,s,w,sites,hatsites,*group,flush=True)
    clean={k:{e:z for e,z in row.items() if z} for k,row in numerators.items() if any(row.values())}
    return groups,clean,local_packets

def top_control(order,path):
    _,data,_=assemble(path)
    for spin,channel in enumerate(("rigid-plus","rigid-minus")):
        older,ef=P.A.raw_spin(order,spin)
        want=defaultdict(lambda:defaultdict(lambda:ZERO))
        for route,n in older.items():
            rt=C.canonical([list(v) for v in route])
            for e,z in n:want[rt][e]+=z
        assert {r:{e:z for e,z in row.items() if z} for r,row in want.items()}=={
                r:row for (ch,r),row in data.items() if ch==channel},(order,channel)
        print("Independent ordinary rigid matrix-chain numerator",channel,ef, len(want),flush=True)

def integrate_one(job):
    (ch,r),num=job
    return [ch,*C.integrate_one((r,num))]

def sum_values(rows,local):
    p,f=[S.expand(sum(S.sympify(row[j]) for row in rows)) for j in (2,3)]
    h=S.expand(sum(local))
    assert S.expand(f.coeff(C.F.LOG)-p)==0
    return dict(pole=str(p),barred_finite=str(f),explicit_hat_finite=str(h),
                routes=len(rows),box_cut_checks=sum(x[4] is not None for x in rows))

def calibrate_lower(results,ref):
    ref=json.loads(ref.read_text())
    if "reference_sums" in ref:
        for ch,row in ref["reference_sums"].items():
            for key,x in row.items():
                y=results[ch]["total"][key]
                assert S.expand(S.sympify(y)-S.sympify(x))==0,(ch,key,x,y)
            print("Independent earlier g^3 invariant masters agree:",ch,flush=True)
        return
    rows=ref["family"]["antifield"]["records"] if "family" in ref else ref["records"]
    for ch,base in (("source-minus","anti-source"),("rigid-minus","anti-bulk")):
        selected=[v for k,group in rows.items() if k.startswith(base)
                  and not (base=="anti-bulk" and len(k.split("|"))==4) for v in group]
        for key in ("pole","barred_finite"):
            expected=S.expand(sum(S.sympify(v[key]) for v in selected))
            got=S.sympify(results[ch]["total"][key])
            assert S.expand(got-expected)==0,(ch,key,got,expected,S.expand(got-expected))
        print("Independent earlier g^3 invariant masters agree:",ch,flush=True)

def main():
    a=argparse.ArgumentParser()
    a.add_argument("raw",type=Path)
    a.add_argument("dest",type=Path)
    a.add_argument("--workers",type=int,default=8)
    a.add_argument("--top-control",type=int,choices=(3,4))
    a.add_argument("--g3-lower-reference",type=Path)
    args=a.parse_args()
    if args.top_control:
        top_control(args.top_control,args.raw)
        return
    groups,data,local=assemble(args.raw)
    sig=hashlib.sha256(args.raw.read_bytes()).hexdigest()
    journal=args.dest.with_suffix(".routes.jsonl")
    got={}
    if journal.exists():
        for l in journal.read_text().splitlines():
            h,row=json.loads(l)
            key=row[0],tuple(map(tuple,row[1]))
            assert h==sig and key in data and key not in got
            got[key]=row
    todo=[(k,num) for k,num in sorted(data.items()) if k not in got]
    if todo:
        with Pool(args.workers) as pool,journal.open("a",buffering=1) as fp:
            for row in pool.imap_unordered(integrate_one,todo):
                fp.write(json.dumps([sig,row])+"\n")
                k=row[0],tuple(map(tuple,row[1]))
                got[k]=row
                print("reduced",*row[:3],flush=True)
    for k,row in got.items():
        assert S.expand(S.sympify(row[2])-local[k][0])==0,(k,row[2],local[k])
    for k,(p,h) in local.items():
        if k not in got:assert p==0
    results={}
    for ch in sorted(set(k[0] for k in local)):
        chan={r:row for (k,r),row in sorted(got.items()) if k==ch}
        chloc={r:hat for (k,r),(_,hat) in local.items() if ch==k}
        topo={str(n):sum_values([row for r,row in chan.items() if len(r)==n],
                                [h for r,h in chloc.items() if len(r)==n]) for n in (2,3,4)}
        total=sum_values(list(chan.values()),list(chloc.values()))
        results[ch]={"total":total,"topologies":topo}
        print(ch,{k:v for k,v in total.items() if k!="barred_finite"},flush=True)
    if args.g3_lower_reference:calibrate_lower(results,args.g3_lower_reference)
    args.dest.write_text(json.dumps({"raw_sha256":sig,"groups":groups,"channels":results,
                                     "routes":[row for _,row in sorted(got.items())]},indent=2)+"\n")

if __name__=="__main__":main()
