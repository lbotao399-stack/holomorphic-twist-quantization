#!/usr/bin/env python3
"""Compare established last-word gauge partitions before the whole word finishes."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json

H=Path(__file__).resolve().parent
R=SourceFileLoader('ref',str(H/'audit-open-derivative-g5-gauge-word-reflection.py')).load_module()

def reflect(row,point):
    r,p,pole,hat,soft=row
    r=tuple(map(tuple,r))
    # The only exterior socket at the source is a vector. Reversal
    # preserves the first assigned exterior vector and the fragment key.
    all_mom=tuple(map(sum,zip(*point)))
    last_options={tuple(a-b for a,b in zip(all_mom,v)) for v in point[1:]}
    P,=set(r)&last_options
    rp=R.canon(tuple(tuple(a-b for a,b in zip(P,x)) for x in r))
    def encode(p):return [[list(k),str(R.Q.to_sympy(z))] for k,z in sorted(p.items())]
    return [list(map(list,rp)),encode(R.rebase(p,P)),pole,hat,encode(R.rebase(soft,P))]

def main():
    p=ArgumentParser()
    for k in ('fragment','census','output'):p.add_argument(k,type=Path)
    a=p.parse_args()
    point=json.loads(a.census.read_text())['external_momenta']
    source=a.fragment.read_bytes()
    w=('mix','gg','3g','3g','3g')
    W={w,w[::-1]}
    ds={}
    for signature,i,row in map(json.loads,source.splitlines()):
        if tuple(row[0]) in W:
            assert row[1:3]==[1,3]
            ds[tuple(row[0]),i]=row
    done={}
    for k in range(4):
        if (w,k) not in ds or (w[::-1],k) not in ds:continue
        v=ds[w,k][6]
        t=ds[w[::-1],k][6]
        cmp=sorted(reflect(row,point) for row in v)
        assert cmp==t,(k,len(cmp),len(t))
        done[k]={"exact_routes":len(t),"exact_numerator_terms":sum(len(r[1])+len(r[4]) for r in t)}
    not_measured={str(k):[list(x) for x in W if (x,k) not in ds] for k in range(4)
                  if not all((x,k) in ds for x in W)}
    out={"fragment_journal_sha256":sha256(source).hexdigest(),"matched_partitions":done,
         "missing_direct_partitions":not_measured}
    a.output.write_text(json.dumps(out,indent=1)+'\n')
    print(out,flush=True)
if __name__=='__main__':main()
