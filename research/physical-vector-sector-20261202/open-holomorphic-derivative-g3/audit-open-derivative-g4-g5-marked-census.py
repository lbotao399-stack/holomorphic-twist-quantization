#!/usr/bin/env python3
"""Independent finite transfer-matrix census before color projection."""
from collections import defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import permutations
from math import factorial
from pathlib import Path
import argparse
import json

H=Path(__file__).resolve().parent
R=SourceFileLoader("complete",str(H/"replay-open-derivative-g4-complete-marked.py")).load_module()
B=R.B

def species(s):
    return (s.f,bool(s.hat)) if s.f=="V" else (s.f,False)

@lru_cache(None)
def transfers(terms,source=False):
    ans=defaultdict(int)
    for t in terms:
        for a,b in permutations(range(len(t.slots)),2):
            rem=[s for i,s in enumerate(t.slots) if i not in (a,b)]
            if any(s.f not in ("V","L") or s.hat for s in rem):continue
            if any(i not in (a,b) for i,_ in t.hat_mom):continue
            n=sum(s.f=="L" for s in rem)
            if n>1:continue
            if source:a,b=b,a
            ans[species(t.slots[a]),species(t.slots[b]),n]+=1
    return ans

def count(source,seq):
    paths=transfers(tuple(source.terms),True)
    for vertex in seq:
        new=defaultdict(int)
        for (a,b,p),m in paths.items():
            for (c,d,q),n in transfers(tuple(vertex.terms)).items():
                if b==c and p+q<=1:
                    new[a,d,p+q]+=m*n
        paths=new
    return sum(u for (a,b,q),u in paths.items() if q==1 and a==b)

class CountWalk(R.Fast):
    def __init__(self,n):
        self.n=n
        self.counts=0
    def emit(self,ts,legs,ext,remaining):
        assert len(remaining)==self.n
        assert sum(f=="L" for _,_,f in remaining)==1
        self.counts+=factorial(self.n-1)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("order",type=int,choices=(4,5))
    p.add_argument("receipts",type=Path,nargs="*")
    a=p.parse_args()
    gg,yy,gh,yyyy=R.M.D.R.ORD
    rows={}
    for name in ("partial","connection"):
        for n in range(4):
            src=R.M.source(name,n)
            if not src.terms:continue
            for vs in R.sequences((gg,yy,yyyy),a.order-n):
                label=f"{name}/{n}/"+"/".join(v.name for v in vs)
                rows[label]=count(src,vs)*factorial(a.order-1)
                walk=CountWalk(a.order)
                walk.run(src,vs,tuple((x,j,"CDEFG"[j]) for j,x in enumerate(("L",)+("V",)*(a.order-1))),a.order)
                assert walk.counts==rows[label],(label,walk.counts,rows[label])
    for file in a.receipts:
        assert rows.keys()==json.loads(file.read_text())["rows"].keys()
        for k,v in json.loads(file.read_text())["rows"].items():
            assert 0<=v["assignments"]<=rows[k] and (rows[k] or v["finite"]=="0")
    by_geom=defaultdict(list)
    for k,v in rows.items():
        name,n,seq=k.split("/",2)
        parts=seq.split("/")
        r=name+"/"+n+"/"+str(len(parts))+" cycle vertices in addition to source"
        by_geom[r].append(v)
    print("ordered sequences",len(rows),"typed nonempty",sum(v>0 for v in rows.values()))
    print("all typed exterior assignments",sum(rows.values()))
    out={"totals":dict((k,[len(v),sum(bool(x) for x in v),sum(v)]) for k,v in by_geom.items()),
         "families":rows}
    (H/f"out/open-relative-g{a.order}-marked-typed-census.json").write_text(json.dumps(out,indent=2)+"\n")
if __name__=="__main__":
    main()
