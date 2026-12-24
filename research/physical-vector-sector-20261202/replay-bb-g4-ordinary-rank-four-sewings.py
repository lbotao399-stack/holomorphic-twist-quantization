#!/usr/bin/env python3
"""Ordinary four-field Ward sewings at the channel-separated rank-four point."""
import argparse
import hashlib
from importlib.machinery import SourceFileLoader
import json
from itertools import combinations
from pathlib import Path

import numpy as np
import sympy as S

HERE=Path(__file__).resolve().parent
def load(name,filename):
    return SourceFileLoader(name,str(HERE/filename)).load_module()

Q=load("rank_four_data","replay-bb-g4-ordinary-rank-four-upper.py")
U=Q.U
P,V=np.array(Q.MOM),np.array(Q.POL)
OUT=HERE/"out/rank-four-separated"
Z=S.Integer(0)
COL=(1,1,2,2)
PROBE=0

class TaggedLogs:
    """Keep each physical subset logarithm independent until after Ward summation."""
    def __init__(self,scales):
        self.masks={n:i for i,n in enumerate(scales,1)}
    def __getattr__(self,key):
        return getattr(S,key)
    def log(self,x):
        assert int(x) in self.masks,x
        return S.Symbol(f"log_subset_{self.masks[int(x)]}")

def tagged(F):
    for f in (F.scalar,F.down,F.finish):
        f.cache_clear()
    F.S=TaggedLogs(Q.geometry()["subset_virtualities"])

def load_json(path):
    return json.loads(path.read_text())

def write_json(path,value):
    path.write_text(json.dumps(value,indent=1)+"\n")

def integrate(F,stem,rows):
    params={"momenta":Q.MOM,"polarizations":Q.POL,"colors":COL}
    tagged(F)
    blob=json.dumps(rows,indent=1)+"\n"
    raw=stem.with_suffix(".direct.json")
    meta={"sha256":hashlib.sha256(blob.encode()).hexdigest(),**params}
    route=stem.with_suffix(".tagged.jsonl")
    expected=json.loads(json.dumps(meta))
    if not route.exists():
        raw.write_text(blob)
        route.write_text(json.dumps(meta)+"\n")
    cache=list(map(json.loads,route.read_text().splitlines()))
    assert cache[0]==expected and len(cache)<=len(rows)+1
    assert raw.read_text()==blob
    a=b=Z
    with route.open("a",buffering=1) as file:
        for i,(r,poly) in enumerate(rows):
            if i+1<len(cache):
                rr,p,f=cache[i+1]
                assert rr==json.loads(json.dumps(r))
                p,f=map(S.sympify,(p,f))
            else:
                p,f=F.reduce(tuple(map(tuple,r)),[(tuple(k),S.expand(S.sympify(v))) for k,v in poly])
                file.write(json.dumps([r,str(p),str(f)])+"\n")
                print(stem.name,"route",i+1,len(rows),p,flush=True)
            a+=p
            b+=f
    a,b=map(S.expand,(a,b))
    assert b.coeff(F.LOG)==a
    return {"pole":str(a),"barred_finite":str(b),"routes":len(rows),**meta}

def lower():
    J=load("lower_rank_four","check-bb-g4-ordinary-lower-finite.py")
    J.P,J.V,J.C=P,V,COL
    seq,g=J.lists()
    for key,items in seq.items():
        for fam,mom,pol,phase in items:
            stem=OUT/f"lower-{key}-{fam}"
            rows,meta=J.item(fam,mom,pol,phase)
            v=integrate(J.F,stem,rows)
            assert S.sympify(v["pole"])==S.sympify(meta["local_pole"])
            write_json(stem.with_suffix(".result.json"),v|meta)
            print(stem.name,v["pole"],meta["hat_finite"],flush=True)

def gluino(slot):
    rows,c=U.G.compute(P,V,slot,PROBE)
    _,h=U.G.compute(P,V,slot,PROBE,True)
    stem=OUT/f"gluino-{slot}"
    v=integrate(Q.F,stem,U.G.exact_raw(rows))
    assert S.sympify(v["pole"])==S.sympify(h["pole"])
    write_json(stem.with_suffix(".result.json"),v|{"wick":c,"local":h})

def transverse(slot):
    A=load("local_transverse","check-bb-g4-ordinary-antifield-transverse-hats.py")
    T,C=A.T,A.C
    m=P[slot]
    pol=V.copy()
    pol[slot]=-(m@m)*V[slot]+m*(m@V[slot])
    assert m@pol[slot]==0
    raw=T.empty()
    sites=local_sites=0
    p=h=0j
    for fam,src,seq,ext in C.census(4):
        if fam!="vector-antifield":continue
        active=[0,slot]+[j for j in range(1,4) if j!=slot]
        ext=[(f,j,C.SYMBOLS[j]) for (f,_,_),j in zip(ext,active)]
        ring=T.Ring(P,pol,ext,fam,PROBE)
        ring.run(T.select(src),tuple(map(T.select,seq)),ext,order=4)
        T.add(raw,ring.rows)
        sites+=ring.sites
        local=A.Local(P,pol,ext,PROBE)
        local.run(src,seq,ext,order=4)
        local_sites+=local.sites
        p+=local.pole
        h+=local.hatfin
    stem=OUT/f"transverse-{slot}"
    v=integrate(Q.F,stem,U.G.exact_raw(raw))
    assert S.sympify(v["pole"])==A.L.num(p)
    write_json(stem.with_suffix(".result.json"),v|{"wick":sites,"local_wick":local_sites,"hat_finite":str(A.L.num(h))})

def bulk(slot,channel):
    B=load("bulk_four_rank_four","check-bb-g4-ordinary-bulk-four-field-finite.py")
    # These module-local inputs are only read by the quartic sewing function.
    B.T.MOM,B.T.POL=P,V
    rows,c=B.E.all_raw(slot,P,V,channel,PROBE,boxes_only=False)
    quartic,q=B.raw_quartic(slot,channel,PROBE)
    stem=OUT/f"bulk-{slot}-{channel}"
    v=integrate(B.F,stem,B.merge(rows,quartic))
    assert S.sympify(v["pole"])==0
    write_json(stem.with_suffix(".result.json"),v|{"cubic":c,"quartic":q,"hat_finite":"0"})

def bulk_lower():
    A=load("bulk_lower_rank_four","check-bb-g4-ordinary-bulk-lower-valence.py")
    A.P,A.V,A.COLOR=P,V,COL
    tagged(A.F)
    A.calibrate()
    out={}
    for n in (2,3):
        for spec in combinations((1,2,3),n):
            act=tuple(j for j in range(4) if j not in spec)
            label="".join(map(str,spec))
            mom=np.array((-sum(P[i] for i in act),*[P[i] for i in act]))
            for adj in (1,2,3):
                t0,v0=A.vary(spec,adj)
                col=(adj,*[COL[i] for i in act])
                w=A.C.structure(*col) if len(col)==3 else int(col[0]==col[1])
                if not w:continue
                for field,term in (("Euler",t0),("rigid",v0)):
                    if field=="Euler":
                        if not term:continue
                        pol=(A.BASIS[1],*[V[j] for j in act]);factor=w*term
                    else:
                        if not any(term):continue
                        pol=(term,*[V[j] for j in act]);factor=S.Integer(w)
                    species=("L" if field=="Euler" else "Vd","L")+("V",)*(len(mom)-2)
                    ext=[(s,j,A.C.SYMBOLS[j]) for j,s in enumerate(species)]
                    out[f"{label}-{field}-{adj}"]=A.integrate(mom,pol,ext,field,factor)
    write_json(OUT/"bulk-lower.result.json",out)

def retag_upper(family):
    original=HERE/"out/rank-four-separated"/f"upper-{family}-{PROBE}"
    stem=OUT/f"upper-{family}-{PROBE}"
    if original!=stem:
        # Only copy newly generated inputs. Tagged routes are segregated.
        for k in ("raw","wick","hat","reduce"):
            p=original.with_suffix(f".{k}.json")
            if p.exists():
                dest=stem.with_suffix(f".{k}.json")
                if dest.exists():assert dest.read_bytes()==p.read_bytes()
                else:dest.write_bytes(p.read_bytes())
    src=stem.with_suffix(".raw.json")
    assert hashlib.sha256(src.read_bytes()).hexdigest()==load_json(stem.with_suffix(".wick.json"))["sha256"]
    ready=stem.with_suffix(".tagged-finite.json")
    if ready.exists():
        v=load_json(ready)
        assert hashlib.sha256((stem.with_suffix(".direct.json")).read_bytes()).hexdigest()==v["sha256"]
        assert load_json(stem.with_suffix(".direct.json"))==load_json(src)
    else:
        v=integrate(Q.F,stem,load_json(src))
        write_json(ready,v)
    hat=stem.with_suffix(".hat.json")
    if not hat.exists():
        print("Barred finite reduction complete; independent local replay pending.",flush=True)
        return
    h=load_json(hat)
    assert S.sympify(v["pole"])==S.sympify(h["pole"]),(v["pole"],h["pole"])
    ordinary=stem.with_suffix(".reduce.json")
    if ordinary.exists():
        sub={S.Symbol(f"log_subset_{j}"):S.log(s)
             for j,s in enumerate(Q.geometry()["subset_virtualities"],1)}
        assert S.expand(S.sympify(v["barred_finite"]).xreplace(sub)-
                        S.sympify(load_json(ordinary)["barred_finite"]))==0
    write_json(stem.with_suffix(".result.json"),v|{"hat_finite":h["explicit_hat_finite"]})

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("family",choices=("lower","gluino","transverse","bulk","bulk-lower","tag"))
    parser.add_argument("--slot",type=int,choices=(1,2,3))
    parser.add_argument("--channel",choices=("Euler","rigid"))
    parser.add_argument("--upper",choices=U.NAMES)
    parser.add_argument("--probe",type=int,choices=range(3),default=0)
    a=parser.parse_args()
    PROBE=a.probe
    COL=U.C.PROBES[4][PROBE]
    if PROBE:OUT=OUT/("".join(map(str,COL)))
    OUT.mkdir(parents=True,exist_ok=True)
    if a.family=="lower":lower()
    if a.family=="gluino":gluino(a.slot)
    if a.family=="transverse":transverse(a.slot)
    if a.family=="bulk":bulk(a.slot,a.channel)
    if a.family=="bulk-lower":bulk_lower()
    if a.family=="tag":retag_upper(a.upper)
