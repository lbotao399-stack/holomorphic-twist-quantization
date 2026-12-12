#!/usr/bin/env python3
"""Certify reflection of every grouped pentagon numerator before halving the jobs."""
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from collections import defaultdict
from pathlib import Path
import argparse
import json
import sympy as S

H=Path(__file__).resolve().parent
R=SourceFileLoader("hex","%s/replay-open-derivative-g5-ordinary-vector-hexagons.py"%H).load_module()

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("raw",type=Path);ap.add_argument("dest",type=Path)
    a=ap.parse_args()
    raw=a.raw.read_bytes()
    data={tuple(map(tuple,r)):(n,p) for r,n,p in json.loads(raw)["pinched_rows"]}
    pairs={}
    for r,(n,p) in data.items():
        P=r[-1]
        rev=tuple(sorted(tuple(x-y for x,y in zip(P,v)) for v in r))
        pairs[r]=rev
        n2,p2=data[rev]
        assert p==p2
        if r>rev:
            continue
        acc=defaultdict(lambda:S.QQ_I.zero)
        for k,z in n:
            c=S.QQ_I.from_sympy(S.sympify(z))*(-1)**sum(k)
            for j,f in R.translated_monomial(tuple(k),tuple(-u for u in P)):
                acc[j]+=c*f
        want={tuple(k):S.QQ_I.from_sympy(S.sympify(z)) for k,z in n2}
        assert {k:z for k,z in acc.items() if z}==want,(r,rev)
    assert all(pairs[s]==r for r,s in pairs.items())
    a.dest.write_text(json.dumps({"raw_sha256":sha256(raw).hexdigest(),
                                  "verified_pairs":[[r,s] for r,s in pairs.items()]})+"\n")
    print("Complete reflected numerator pairs",sum(r!=s for r,s in pairs.items())//2)
if __name__=="__main__":main()
