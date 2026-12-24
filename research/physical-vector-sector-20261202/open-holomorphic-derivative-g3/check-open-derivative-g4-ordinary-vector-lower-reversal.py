#!/usr/bin/env python3
"""Verify orientation reversal before merging the scalar route geometries."""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import comb,prod
import json
from pathlib import Path
import sys
import sympy as S

ZERO=S.Integer(0)
@lru_cache(None)
def expand(k,p):
    return tuple((a,(-1)**sum(k)*prod(comb(b,j)*v**(b-j) for j,b,v in zip(a,k,p)))
                 for a in product(*(range(v+1) if j else (v,) for v,j in zip(k,p))))

def do(raw):
    db={}
    for n,k,g,w,mode,_,data in raw:
        db[k,g,w,mode]={tuple(map(tuple,r)):{(tuple(e),h,o):S.sympify(z) for e,h,o,z in row}
                        for r,row in data}
    checks=0
    for (k,g,w,mode),routes in sorted(db.items()):
        other=db[k,g,w[::-1],mode]
        assert len(routes)==len(other),(k,g,w,mode,len(routes),len(other))
        for r,row in routes.items():
            p=r[-1]
            rr=tuple(tuple(a-b for a,b in zip(p,v)) for v in reversed(r))
            mirror=defaultdict(lambda:ZERO)
            for (e,h,o),z in row.items():
                assert h%2==0,(r,h)
                for a,c in expand(e,p) if mode=="raw" else ((e,1),):
                    mirror[a,h,o]+=z*c
            assert {k:S.expand(z) for k,z in mirror.items() if z}==other[rr],(k,g,w,mode,r,rr)
            checks+=1
    return checks

if __name__=="__main__":
    print("Exact orientation-reversal checks:",do(json.loads(Path(sys.argv[1]).read_text())))
