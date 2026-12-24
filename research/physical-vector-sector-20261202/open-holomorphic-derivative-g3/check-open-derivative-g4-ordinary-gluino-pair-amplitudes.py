#!/usr/bin/env python3
"""Reduce exact routed ordinary gluino-pair numerators and independently check boxes."""
import argparse
from collections import defaultdict
from importlib.machinery import SourceFileLoader
import hashlib,json
from multiprocessing import Pool
from pathlib import Path
import sympy as S
H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/f"{n}.py")).load_module()
P=load("replay-open-derivative-g4-ordinary-gluino-pair-pentagons")
K=load("check-open-derivative-g4-ordinary-vector-pentagon-cuts")
C,R=P.C,P.V

def aggregate(path):
    prelim=defaultdict(lambda:defaultdict(lambda:defaultdict(lambda:S.S.Zero)))
    uv=defaultdict(lambda:defaultdict(lambda:[S.S.Zero,S.S.Zero]))
    tally=defaultdict(lambda:defaultdict(int))
    for slot,word,mode,n,recs in json.loads(path.read_text()):
        tally[slot][mode]+=n
        for r,*data in recs:
            r=tuple(map(tuple,r))
            if mode=="hat":
                for j,x in enumerate(data):uv[slot][r][j]+=S.sympify(x)
            else:
                for k,v in data[0]:prelim[slot][r][tuple(k)]+=S.sympify(v)
    out={}
    for slot,u in prelim.items():
        d={r:[(k,S.expand(z)) for k,z in sorted(row.items()) if z] for r,row in u.items()}
        d={r:row for r,row in d.items() if row}
        for r,n in d.items():
            assert C.reflected_numerator(n,r[-1])==d[C.reflected(r)],(slot,r)
        out[slot]=d
    return out,uv,tally

def reduce_job(job):
    slot,r,p=job
    return slot,*C.contract((r,p))

def main():
    a=argparse.ArgumentParser()
    a.add_argument("order",type=int,choices=(3,4))
    a.add_argument("raw",type=Path)
    a.add_argument("out",type=Path)
    a.add_argument("--journal",type=Path)
    a.add_argument("--workers",type=int,default=6)
    a.add_argument("--local-only",action="store_true")
    b=a.parse_args()
    data,uv,tally=aggregate(b.raw)
    results={}
    jobs=[]
    for slot,d in sorted(data.items()):
        info={"ordered_routes":len(d),"nonzero_monomials":sum(map(len,d.values())),
              "colored_assignments":tally[slot]}
        if b.order==3:
            info["barred_boxes"]=R.masters(d)
        else:
            loc=R.ordinary_poles(d)
            for r,p in loc["per_route"]:assert S.sympify(p)==uv[slot][r][0],(slot,r,p,uv[slot][r])
            for r,v in uv[slot].items():
                if r not in d:assert v[0]==0
            info.update(barred_pole=loc["total"],hat_finite=str(S.expand(sum(v[1] for v in uv[slot].values()))))
            jobs.extend((slot,r,n) for r,n in sorted(d.items()) if r<=C.reflected(r))
        results[str(slot)]=info
    if b.order==3:
        ref=json.loads((H/"out/open-relative-g3-box-corrected-validated.json").read_text())["masters"]
        co=defaultdict(lambda:S.S.Zero)
        for a in results.values():
            for k,z in a["barred_boxes"].items():co[k]+=S.sympify(z)
        assert {k:str(S.expand(z)) for k,z in sorted(co.items()) if S.expand(z)}=={k:v["rows"]["gluino-pair"] for k,v in ref.items()}
    if b.order==4 and not b.local_only:
        assert b.journal
        sig=hashlib.sha256(repr(jobs).encode()).hexdigest()
        found={}
        if b.journal.exists():
            for l in b.journal.read_text().splitlines():
                s,slot,r,p,f,ms=json.loads(l)
                assert sig==s
                found[slot,tuple(map(tuple,r))]=(p,f,ms)
        todo=[x for x in jobs if (x[0],x[1]) not in found]
        if todo:
            with Pool(b.workers) as pool:
                for slot,r,p,f,ms in pool.imap_unordered(reduce_job,todo):
                    with b.journal.open("a") as fp:fp.write(json.dumps([sig,slot,r,p,f,ms])+"\n")
                    found[slot,r]=(p,f,ms)
                    print("integrated",slot,r,p,flush=True)
        for slot,d in sorted(data.items()):
            f,p=S.S.Zero,S.S.Zero
            ms={}
            for r in d:
                pp,ff,x=found[slot,min(r,C.reflected(r))]
                p+=S.sympify(pp);f+=S.sympify(ff);ms.update(x)
            p,f=map(S.expand,(p,f))
            assert str(p)==results[str(slot)]["barred_pole"]
            assert p==f.coeff(R.F.LOG)
            boxes,rs=K.direct(d)
            assert boxes=={str(k):str(f.coeff(k)) for k in sorted(f.free_symbols,key=str) if k.name.startswith("box_")}
            results[str(slot)].update(barred_finite=str(f),box_coefficients=boxes,
                maximal_cuts=sum(len(z) for _,z in rs),
                scalar_masters={k:v for k,v in sorted(ms.items()) if S.Symbol(k) in f.free_symbols})
    for slot,x in results.items():
        print(slot,{k:v for k,v in x.items() if k not in ("barred_finite","scalar_masters","box_coefficients")},flush=True)
    b.out.write_text(json.dumps(results,indent=2)+"\n")

if __name__=="__main__":
    main()
