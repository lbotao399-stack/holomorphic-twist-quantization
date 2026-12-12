#!/usr/bin/env python3
"""Complete four-field ordinary bulk amplitudes for one tree-source spectator."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import permutations
from pathlib import Path
import argparse,hashlib,json
import sympy as S
d=Path(__file__).resolve().parent
E=SourceFileLoader("endpoint",str(d/"check-bb-g4-ordinary-bulk-endpoints.py")).load_module()
T,C,M,L,F=E.T,E.C,E.M,E.L,E.F
Z=S.Integer(0)

def quartic(which):
    gg,g4,mix=M.gaugino_gluon(),C.W.g4,M.mixing()
    if which=="Euler":
        for v in sorted(set(permutations((gg,gg,g4))),key=lambda s:tuple(x.name for x in s)):
            yield v[0],v[1:],S.Rational(1,3)
    else:
        root=L.v_dd_vertex()
        for v in sorted(set(permutations((gg,g4,mix))),key=lambda s:tuple(x.name for x in s)):
            yield root,v,S.Integer(1)

def raw_quartic(j,which,probe=0):
    m,pol,ext,factor=E.project(j,T.MOM,T.POL,which)
    raw=defaultdict(lambda:defaultdict(lambda:Z))
    sites=rechecks=0
    for src,seq,w in quartic(which):
        ring=E.Bulk(m,pol,ext,probe,False)
        ring.run(T.select(src),tuple(map(T.select,seq)),ext,order=sum(q.order for q in seq))
        print("quartic",j,which,src.name,[q.name for q in seq],ring.sites,flush=True)
        sites+=ring.sites;rechecks+=ring.check
        for r,row in ring.rows.items():
            for k,v in row.items():raw[r][k]+=factor*w*L.num(v)
    out=[]
    for r,row in sorted(raw.items()):
        a=[(k,str(S.expand(v))) for k,v in sorted(row.items()) if v]
        if a:out.append((r,a))
    assert all(len(set(r))==3 for r,p in out)
    return out,{"wick_assignments":sites,"tensor_replays":rechecks,"routes":len(out)}

def merge(cub,q):
    res=defaultdict(lambda:defaultdict(lambda:Z))
    for r,row in cub+q:
        rt=tuple(map(tuple,r))
        for k,z in row:res[rt][tuple(k)]+=S.sympify(z)
    return [(r,[(k,str(S.expand(z))) for k,z in sorted(row.items()) if z]) for r,row in sorted(res.items())]

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--spectator",type=int,choices=(1,2,3),required=True)
    p.add_argument("--channel",choices=("Euler","rigid"),required=True)
    a=p.parse_args()
    j,k=a.spectator,a.channel
    src=d/f"out"/f"bb-g4-bulk-endpoint-{j}-{k}"
    pre=d/f"out"/f"bb-g4-bulk-four-field-{j}-{k}"
    cp=pre.with_suffix(".routes.jsonl")
    rc=src.with_suffix(".raw.json")
    tag=json.loads(src.with_suffix(".wick.json").read_text())
    assert tag["sha256"]==hashlib.sha256(rc.read_bytes()).hexdigest()
    c=json.loads(rc.read_text())
    q,s=raw_quartic(j,k)
    r=merge(c,q)
    full=json.dumps(r,indent=1)+"\n"
    meta={"spectator":j,"channel":k,"quartic":s,"cubic":tag,
          "merged_numerator_sha256":hashlib.sha256(full.encode()).hexdigest()}
    pre.with_suffix(".raw.json").write_text(full)
    if not cp.exists():cp.write_text(json.dumps(meta)+"\n")
    cache=[json.loads(x) for x in cp.read_text().splitlines()]
    assert cache[0]==meta and len(cache)-1<=len(r)
    totals=[Z,Z]
    with cp.open("a",buffering=1) as f:
        for i,(rt,row) in enumerate(r):
            if i+1<len(cache):
                key,nums=cache[i+1]
                assert key==[list(v) for v in rt]
                val=tuple(map(S.sympify,nums))
            else:
                val=F.reduce(rt,row)
                f.write(json.dumps([rt,list(map(str,val))])+"\n")
                print("four-field reduction",j,k,i+1,"of",len(r),flush=True)
            for n in (0,1):totals[n]+=val[n]
    pole,fin=map(S.expand,totals)
    assert pole==fin.coeff(F.LOG)==0
    expect=json.loads(src.with_suffix(".box.json").read_text())
    assert all(S.expand(fin.coeff(S.Symbol(z))-S.sympify(v))==0 for z,v in expect.items())
    assert all(z.name in expect for z in fin.free_symbols if z.name.startswith("box_"))
    result=meta|{"pole":str(pole),"barred_finite":str(fin),
                 "triangle_classes":sum(z.name.startswith("triangle_") for z in fin.free_symbols)}
    pre.with_suffix(".json").write_text(json.dumps(result,indent=1)+"\n")
    print("Complete four-field finite",j,k,pole,"triangles",result["triangle_classes"],flush=True)
if __name__=="__main__":main()
