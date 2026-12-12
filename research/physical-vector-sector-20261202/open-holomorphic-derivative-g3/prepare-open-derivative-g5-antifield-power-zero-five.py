#!/usr/bin/env python3
"""Extract a reversal-closed endpoint-free linear antifield subtotal."""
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
    a.add_argument('--denominators',type=int,default=5,choices=(5,6))
    a.add_argument('--channel',choices=('rigid-plus','rigid-minus'))
    a.add_argument('--unpinched',type=Path,help='Write the original barred numerator rows for independent integration')
    a.add_argument('--words',nargs='+',help='Select only a reversal-closed set of words for a scoped check')
    a.add_argument('--source-power',type=int,choices=(0,1),default=0)
    p=a.parse_args()
    m=p.denominators
    expected={j for j in C.census() if j[2]==p.source_power and len(j[3])+1==m
              and (p.channel is None or j[1].startswith(p.channel+"/"))}
    if p.source_power==0:
        assert len(expected)==(24 if m==5 else 10)//(1 if p.channel is None else 2)
    else:
        assert m==5 and p.channel is None and len(expected)==18
    if p.words:
        words=set(p.words)
        assert all(w[::-1] in words for w in words)
        expected={key for key in expected if key[3] in words}
        assert {key[3] for key in expected}==words

    data=p.journal.read_bytes()
    data=b'\n'.join(data.split(b'\n')[:-1])
    inp={tuple(r[:5]):r for line in data.splitlines() for _,r in [json.loads(line)] if tuple(r[:5]) in expected}
    assert set(inp)==expected,("missing endpoint-free words",sorted(expected-set(inp)))
    den=1
    seen={}
    hats=Counter()
    for key,r in sorted(inp.items()):
        for q,ts in r[6]:
            r=tuple(map(tuple,q))
            assert len(r)==m
            C.pinch_check(r)
            for e,h,k,z in ts:
                assert (h==k==0 or (k>=1 and h%2==0)) and sum(e)+h<=2*m-5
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
    original={"denominator":den,"groups":raw}
    if p.unpinched:
        p.unpinched.write_text(json.dumps(original,separators=(',',':'))+'\n')
    orig,g=C.G.produce(original)
    d={"source_prefix_sha256":sha256(data+b'\n').hexdigest(),"word_count":len(inp),
       "rank_and_reversal_checks":len(seen),"raw_hat_ranks":[[h,k,n] for (h,k),n in sorted(hats.items())],
       "canonical_five_routes_by_channel":dict(Counter(c for c,*_ in g))}
    assert all(len(r)==5 for c,r,*_ in g)
    p.grouped.write_text(json.dumps({"groups":g},separators=(',',':'))+'\n')
    p.metadata.write_text(json.dumps(d,indent=1)+'\n')
    print(d,flush=True)

if __name__=='__main__':main()
