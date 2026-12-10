#!/usr/bin/env python3
"""Independent direct six-denominator integration of the complete ordinary packet."""
from collections import Counter
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from math import fsum
from multiprocessing import Pool
from pathlib import Path
import argparse,json
import sympy as S
H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
G=load("group-open-derivative-g5-mixed-upper-integer")
P=load("check-open-derivative-g5-ordinary-gluino-pair-parameter")

def work(a):
    q,d,pol,n=a
    terms=tuple((e,(S.Integer(x)+S.I*S.Integer(y))/d) for e,(x,y) in sorted(pol.items()))
    return q,[complex(P.simplex(q,terms,k)) for k in n]

def main():
    a=argparse.ArgumentParser()
    for f in ("raw","journal","dest"):a.add_argument(f,type=Path)
    a.add_argument("--orders",nargs='+',type=int,default=(10,14,18))
    a.add_argument("--workers",type=int,default=4)
    p=a.parse_args()
    b=p.raw.read_bytes();d=json.loads(b)
    src=sha256(b).hexdigest()
    sig=sha256(repr((src,p.orders)).encode()).hexdigest()
    rows={q:v for (ch,q),v in G.rows(d).items() if v}
    assert len(rows)==16
    assert all(len(q)==len(set(q))==6 for q in rows)
    done={}
    if p.journal.exists():
        for line in p.journal.read_text().splitlines():
            h,r,vals=json.loads(line)
            r=tuple(map(tuple,r))
            assert h==sig and r in rows and r not in done
            done[r]=list(map(complex,vals))
    pending=[(q,d["denominator"],v,p.orders) for q,v in sorted(rows.items()) if q not in done]
    with Pool(p.workers) as pool,p.journal.open('a',buffering=1) as fp:
        for r,vals in pool.imap_unordered(work,pending,chunksize=1):
            done[r]=vals
            fp.write(json.dumps([sig,r,list(map(str,vals))],separators=(',',':'))+'\n')
            print(len(done),r,str(vals[-1]),flush=True)
    result=[]
    for i,k in enumerate(p.orders):
        v=[t[i] for _,t in sorted(done.items())]
        q=complex(fsum(x.real for x in v),fsum(x.imag for x in v))
        result.append({"order":k,"signed_finite":str(q),"literal_finite":str(-q/4)})
    d={"integer_sha256":src,"quadrature_census":len(done),"orders":result}
    p.dest.write_text(json.dumps(d,indent=2)+'\n')
    print(d,flush=True)
if __name__=="__main__":main()
