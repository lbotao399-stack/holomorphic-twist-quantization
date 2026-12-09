#!/usr/bin/env python3
"""Journaled finite output for grouped mixed pinches, sharing the scalar cache."""
import argparse
from collections import defaultdict
from hashlib import sha256
from importlib.machinery import SourceFileLoader
import json
from multiprocessing import Pool
from pathlib import Path
import sympy as S
H=Path(__file__).resolve().parent
A=SourceFileLoader("sparse",str(H/"fast-open-derivative-g5-mixed-upper-laurent.py")).load_module()
A.install()
F=A.F
Z=S.S.Zero

def work(job):
    route,channels=job
    output=[]
    for ch,d,ps in channels:
        p,f=F.reduce(route,[(tuple(e),(S.Integer(a)+S.I*S.Integer(b))/d) for e,a,b in ps])
        assert f.coeff(F.LOG)==p
        mm={k.name:F.MASTER[k] for k in f.free_symbols if k in F.MASTER}
        output.append([ch,str(p),str(f),mm])
    return route,output

def main():
    a=argparse.ArgumentParser()
    for name in ("raw","dest","journal"):
        a.add_argument(name,type=Path)
    a.add_argument("--workers",type=int,default=8)
    a.add_argument("--limit",type=int)
    p=a.parse_args()
    b=p.raw.read_bytes()
    sig=sha256(b).hexdigest()
    rows=defaultdict(list)
    for ch,r,d,ps in json.loads(b)["groups"]:
        rows[tuple(map(tuple,r))].append((ch,d,ps))
    outputs={}
    if p.journal.exists():
        for line in p.journal.read_text().splitlines():
            src,route,parts=json.loads(line)
            r=tuple(map(tuple,route))
            assert src==sig and r in rows and r not in outputs
            outputs[r]=parts
    worklist=[(r,g) for r,g in sorted(rows.items()) if r not in outputs]
    print("shared scalar geometries",len(rows),"remaining",len(worklist),flush=True)
    if worklist:
        with Pool(p.workers) as ex,p.journal.open("a",buffering=1) as fp:
            for r,x in ex.imap_unordered(work,worklist[:p.limit],chunksize=1):
                fp.write(json.dumps([sig,r,x],separators=(",",":"))+"\n")
                outputs[r]=x
                print(len(outputs),len(r),[(ch,po) for ch,po,*_ in x],flush=True)
    if len(outputs)!=len(rows):return
    totals=defaultdict(lambda:[0,A.I.zero,defaultdict(lambda:A.I.zero),{}])
    for r,x in sorted(outputs.items()):
        for ch,pole,finite,masters in x:
            r=totals[ch]
            r[0]+=1
            r[1]+=A.I.from_sympy(S.sympify(pole))
            for k,c in A.split(S.sympify(finite)).items():r[2][k]+=c
            r[3].update(masters)
    out={}
    for ch,(count,pole,parts,masters) in sorted(totals.items()):
        assert pole==A.I.zero and not parts[F.LOG]
        f=A.expr(parts)
        out[ch]={"pole":"0","barred_finite":str(f),"reduced_groups":count,
                 "masters":{k:v for k,v in sorted(masters.items()) if S.Symbol(k) in f.free_symbols}}
    p.dest.write_text(json.dumps({"input_sha256":sig,"shared_geometry_count":len(rows),"channels":out},
                                  separators=(",",":"))+"\n")

if __name__=="__main__":main()
