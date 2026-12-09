#!/usr/bin/env python3
"""Journaled finite tensor reduction of the affine-pinch image of the vector hexagons."""
import argparse, hashlib, json
from importlib.machinery import SourceFileLoader
from pathlib import Path
from multiprocessing import Pool
import sympy as S

H=Path(__file__).resolve().parent
R=SourceFileLoader("hexagon",str(H/"replay-open-derivative-g5-ordinary-vector-hexagons.py")).load_module()
F=R.F

def contract(raw):
    rt,num,want=raw
    p,f=F.reduce(rt,num)
    assert p==S.sympify(want),(rt,p,want)
    assert S.expand(f.coeff(F.LOG)-p)==0,(rt,p,f)
    return rt,str(p),str(f),{str(z):F.MASTER[z] for z in f.free_symbols if z in F.MASTER}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("raw",type=Path)
    ap.add_argument("journal",type=Path)
    ap.add_argument("dest",type=Path)
    ap.add_argument("--workers",type=int,default=3)
    ap.add_argument("--limit",type=int)
    ap.add_argument("--verified-reflections",type=Path)
    a=ap.parse_args()
    data=a.raw.read_bytes()
    sig=hashlib.sha256(data).hexdigest()
    p=json.loads(data)
    tasks=[(tuple(map(tuple,r)),[(tuple(k),S.sympify(c)) for k,c in items],pole)
           for r,items,pole in p["pinched_rows"]]
    seen={}
    if a.journal.exists():
        for line in a.journal.read_text().splitlines():
            h,r,pole,f,sc=json.loads(line)
            assert h==sig
            seen[tuple(map(tuple,r))]=(pole,f,sc)
    assert set(seen)<=set(x[0] for x in tasks)
    if a.verified_reflections:
        receipt=json.loads(a.verified_reflections.read_text())
        assert receipt["raw_sha256"]==sig
        reflected={tuple(map(tuple,r)):tuple(map(tuple,s))
                   for r,s in receipt["verified_pairs"]}
        assert set(reflected)==set(x[0] for x in tasks)
        assert all(reflected[s]==r for r,s in reflected.items())
    else:
        reflected={r:r for r,_,_ in tasks}
    representatives={}
    for task in tasks:
        r=task[0]
        representatives.setdefault(min(r,reflected[r]),task)
    covered={min(r,reflected[r]) for r in seen}
    pending=[x for k,x in representatives.items() if k not in covered][:a.limit]
    def read(seq):
        for r,pole,f,sc in seq:
            with a.journal.open("a") as log:
                log.write(json.dumps([sig,r,pole,f,sc],separators=(",",":"))+"\n")
            seen[r]=(pole,f,sc)
            print("completed",len(seen),"of",len(tasks),"route",r,"pole",pole,flush=True)
    if pending:
        with Pool(a.workers) as pool:
            read(pool.imap_unordered(contract,pending,chunksize=1))
    for r,s in reflected.items():
        if s not in seen:
            continue
        if r in seen:
            assert all(S.expand(S.sympify(v)-S.sympify(w))==0
                       for v,w in zip(seen[r][:2],seen[s][:2]))
        else:
            seen[r]=seen[s]
    if len(seen)!=len(tasks):
        return
    p0,f0=map(S.expand,(sum(S.sympify(v[0]) for v in seen.values()),
                        sum(S.sympify(v[1]) for v in seen.values())))
    assert p0==S.sympify(p["barred_pole"])
    assert f0.coeff(F.LOG)==p0
    masters={}
    for r in sorted(seen):
        masters.update(seen[r][2])
    payload={"input_sha256":sig,"routes":len(seen),"pole":str(p0),"barred_finite":str(f0),
             "scalar_masters":{z:masters[z] for z in sorted(masters) if S.Symbol(z) in f0.free_symbols}}
    a.dest.write_text(json.dumps(payload,indent=1)+"\n")

if __name__=="__main__":
    main()
