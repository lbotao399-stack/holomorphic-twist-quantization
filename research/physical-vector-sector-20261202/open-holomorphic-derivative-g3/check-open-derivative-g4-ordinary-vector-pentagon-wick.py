#!/usr/bin/env python3
"""Check each representative barred chain by a direct Wick-slot replay."""
import argparse
import hashlib
from importlib.machinery import SourceFileLoader
from itertools import permutations
import json
from multiprocessing import Pool
from pathlib import Path
import numpy as np

H=Path(__file__).resolve().parent
C=SourceFileLoader("vector_master",str(H/"check-open-derivative-g4-ordinary-vector-pentagon-masters.py")).load_module()
R=C.R

def datum(job):
    p,r,num=job
    w,n=R.assemble(4,chosen=p)
    assert w=={r:num},p
    return dict(leg_order=p,route=r,color_surviving=n,monomials=len(num),
                sha256=hashlib.sha256(repr(num).encode()).hexdigest())

def main():
    a=argparse.ArgumentParser()
    a.add_argument("out",type=Path)
    a.add_argument("journal",type=Path)
    a.add_argument("--workers",type=int,default=3)
    b=a.parse_args()
    mom,_,_=R.settings(4)
    dirs={tuple(map(tuple,np.vstack((np.zeros(4,dtype=int),np.cumsum(mom[list(p)],axis=0))).tolist())):p
          for p in permutations(range(4))}
    raw=R.matrix_chain(4)
    jobs=[(dirs[r],r,v) for r,v in sorted(raw.items()) if r<=C.reflected(r)]
    seen={}
    if b.journal.exists():
        for row in map(json.loads,b.journal.read_text().splitlines()):
            p=tuple(row["leg_order"])
            assert p not in seen
            seen[p]=row
        for p,r,num in jobs:
            if p in seen:
                assert hashlib.sha256(repr(num).encode()).hexdigest()==seen[p]["sha256"]
    work=[j for j in jobs if j[0] not in seen]
    if work:
        with Pool(b.workers) as pool:
            for row in pool.imap_unordered(datum,work):
                with b.journal.open("a") as f:f.write(json.dumps(row)+"\n")
                seen[tuple(row["leg_order"])]=row
                print("Wick",row["leg_order"],row["color_surviving"],row["monomials"],flush=True)
    b.out.write_text(json.dumps(dict(representative_routes=[seen[p] for p,_,_ in jobs]),indent=2)+"\n")

if __name__=="__main__":
    main()
