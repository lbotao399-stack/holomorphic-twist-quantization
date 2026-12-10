#!/usr/bin/env python3
"""Extract the completed endpoint-free five-denominator linear antifield subtotal."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from math import lcm
from pathlib import Path
import json

H=Path(__file__).resolve().parent
C=SourceFileLoader('af_audit',str(H/'check-open-derivative-g5-ordinary-gaugino-antifield.py')).load_module()

def main():
    a=ArgumentParser()
    for n in ('journal','grouped','metadata'):a.add_argument(n,type=Path)
    p=a.parse_args()
    expected={j for j in C.census() if not j[2] and len(j[3])==4}
    data=p.journal.read_bytes()
    data=b'\n'.join(data.split(b'\n')[:-1])
    inp={tuple(r[:5]):r for line in data.splitlines() for _,r in [json.loads(line)] if tuple(r[:5]) in expected}
    assert set(inp)==expected and len(inp)==24
    den=1
    seen={}
    hats=Counter()
    for key,r in sorted(inp.items()):
        for q,ts in r[6]:
            r=tuple(map(tuple,q))
            assert len(r)==5
            C.pinch_check(r)
            for e,h,k,z in ts:
                assert (h==k==0 or (k>=1 and h%2==0)) and sum(e)+h<=5
                hats[h,k]+=1
                a=C.J.parts(z)
                den=lcm(den,*(x.denominator for x in a))
                v=seen.setdefault((key,r,h,k),{})
                assert tuple(e) not in v
                v[tuple(e)]=a
    assert not den&(den-1)
    encode=lambda v:{e:tuple(int(den*x) for x in a) for e,a in v.items()}
    raw=[]
    for (key,r,h,k),f in sorted(seen.items()):
        pol=encode(f)
        q,w=C.J.orient(r,pol)
        assert w==encode(seen[(*key[:3],key[3][::-1],key[4]),q,h,k])
        if h==k==0:
            raw.append([key[1].split('/')[0],0,r,[[e,*a] for e,a in sorted(pol.items())]])
    orig,g=C.G.produce({"denominator":den,"groups":raw})
    d={"source_prefix_sha256":sha256(data+b'\n').hexdigest(),"word_count":len(inp),
       "rank_and_reversal_checks":len(seen),"raw_hat_ranks":[[h,k,n] for (h,k),n in sorted(hats.items())],
       "canonical_five_routes_by_channel":dict(Counter(c for c,*_ in g))}
    assert all(len(r)==5 for c,r,*_ in g)
    p.grouped.write_text(json.dumps({"groups":g},separators=(',',':'))+'\n')
    p.metadata.write_text(json.dumps(d,indent=1)+'\n')
    print(d,flush=True)

if __name__=='__main__':main()
