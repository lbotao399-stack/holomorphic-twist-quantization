#!/usr/bin/env python3
"""Full one-loop tensor reduction by ordered route, with exact reversal check."""
import argparse,hashlib,json
from collections import defaultdict
from functools import partial
from importlib.machinery import SourceFileLoader
from itertools import product
from math import comb,prod
from multiprocessing import Pool
from pathlib import Path
import sympy as S

H=Path(__file__).resolve().parent
R=SourceFileLoader("vector_pentagon",str(H/"replay-open-derivative-g4-ordinary-vector-pentagons.py")).load_module()
F=R.F

def reflected(routes):
    P=routes[-1]
    return tuple(tuple(x-y for x,y in zip(P,r)) for r in routes[::-1])

def reflected_numerator(num,P):
    out=defaultdict(lambda:S.S.Zero)
    for powers,c in num:
        for k in product(*(range(v+1) if p else (v,) for v,p in zip(powers,P))):
            out[k]+=c*(-1)**sum(powers)*prod(comb(v,j)*p**(v-j) for v,j,p in zip(powers,k,P))
    return [(k,S.expand(c)) for k,c in sorted(out.items()) if c]

def contract(task,box_ref=None):
    routes,num=task
    p,f=F.reduce(routes,num)
    pred=S.sympify(R.ordinary_poles({routes:num})['total'])
    assert S.expand(p-pred)==0,(routes,p,pred)
    assert S.expand(f.coeff(F.LOG)-p)==0,(routes,f.coeff(F.LOG),p)
    return routes,str(p),str(f),{str(k):v for k,v in F.MASTER.items() if k in f.free_symbols}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("dest",type=Path)
    ap.add_argument("--workers",type=int,default=3)
    ap.add_argument("--journal",type=Path,required=True)
    ap.add_argument("--boxes",type=Path)
    b=ap.parse_args()
    raw=R.matrix_chain(4)
    for r,num in raw.items():
        assert reflected_numerator(num,r[-1])==raw[reflected(r)],r
    jobs=[(r,v) for r,v in sorted(raw.items()) if r<=reflected(r)]
    assert len(raw)==12 and len(jobs)==6
    sig=hashlib.sha256(repr(jobs).encode()).hexdigest()
    db={}
    if b.journal.exists():
        for l in b.journal.read_text().splitlines():
            digest,r,p,f,routes=json.loads(l)
            assert digest==sig
            key=tuple(map(tuple,r))
            assert key not in db
            db[key]=(p,f,routes)
    work=[(r,n) for r,n in jobs if r not in db]
    def write(results):
        for r,p,f,masters in results:
            with b.journal.open("a") as log:log.write(json.dumps([sig,r,p,f,masters])+"\n")
            db[r]=(p,f,masters)
            print("finished",r,p,len(masters),flush=True)
    if b.workers>1 and work:
        with Pool(b.workers) as pool:write(pool.imap_unordered(contract,work))
    else:write(map(contract,work))
    p,f=S.S.Zero,S.S.Zero
    keys={}
    for r in raw:
        p0,f0,ms=db[min(r,reflected(r))]
        p+=S.sympify(p0);f+=S.sympify(f0)
        keys.update(ms)
    p,f=map(S.expand,(p,f))
    boxes={str(z):str(f.coeff(z)) for z in sorted(f.free_symbols,key=str) if z.name.startswith("box_")}
    if b.boxes:
        other=json.loads(b.boxes.read_text())['box_coefficients']
        assert boxes==other,(boxes,other)
    assert p==S.sympify(R.ordinary_poles(raw)['total'])
    assert f.coeff(F.LOG)==p
    result={"pole":str(p),"barred_finite":str(f),"box_coefficients":boxes,
            "scalar_masters":{k:v for k,v in sorted(keys.items()) if S.Symbol(k) in f.free_symbols},
            "representative_routes":[[r,*v] for r,v in sorted(db.items())]}
    b.dest.write_text(json.dumps(result,indent=2)+"\n")
    print("full barred",p,len(boxes),"boxes",sum(z.name.startswith("triangle_") for z in f.free_symbols),"triangles",flush=True)

if __name__=="__main__":main()
