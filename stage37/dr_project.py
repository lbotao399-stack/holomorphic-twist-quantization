"""Contract the open colour network by the gl(N) double-line identity exactly.

Two external matrix units and the matrix entry (0,2) isolate the ordered open
word. N^2 is counted by closed index loops. No colour fitting is used.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import product
from fractions import Fraction
from pathlib import Path
import argparse
import json
import gzip
import math

HERE=Path(__file__).resolve().parent
class Join:
    def __init__(self):
        self.parents={}
    def root(self,a):
        b=self.parents.setdefault(a,a)
        if a!=b:
            self.parents[a]=self.root(b)
        return self.parents[a]
    def merge(self,a,b):
        self.parents[self.root(a)]=self.root(b)

@lru_cache(None)
def planar(fs,ds,word,reverse):
    labels=Join()
    for a,b in ds:
        labels.merge(a,b)
    result=0
    ext1,ext2=(("D","C") if reverse else ("C","D"))
    ext={labels.root(ext1):(0,1),labels.root(ext2):(1,2)}
    if len(ext)!=2:
        return 0
    for choices in product((0,1),repeat=len(fs)):
        joins=Join(); occ=defaultdict(list)
        for n,(trace,rev) in enumerate(zip(fs,choices)):
            tr=(trace[0],trace[2],trace[1]) if rev else trace
            for j,t in enumerate(tr):
                occ[labels.root(t)].append(((n,j),(n,(j+1)%3)))
        for j,t in enumerate(word):
            occ[labels.root(t)].append(((-1,j),(-1,j+1)))
        fixed=[((-1,0),0),((-1,len(word)),2)]
        for k,ids in occ.items():
            if k in ext:
                assert len(ids)==1
                fixed+=list(zip(ids[0],ext[k]))
            else:
                assert len(ids)==2,(k,ids,fs,ds)
                (a,b),(c,d)=ids
                joins.merge(a,d);joins.merge(b,c)
        assigned={}
        for slot,v in fixed:
            root=joins.root(slot)
            if root in assigned and assigned[root]!=v:
                break
            assigned[root]=v
        else:
            allroots={joins.root(j) for j in list(joins.parents)}
            # Closed free generator chains without a trace occurrence supply N^2.
            absent={labels.root(k) for k in labels.parents if labels.root(k) not in occ and labels.root(k) not in ext}
            power=len(allroots)-len(assigned)+2*len(absent)
            if power==2:
                result+=(-1)**sum(choices)
    return result

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("folder",type=Path)
    parser.add_argument("--name",default="dr_cff")
    parser.add_argument("--expected",type=int)
    parser.add_argument("--external",choices=("LL","cL","Lc"),default="LL")
    args=parser.parse_args()
    sums=defaultdict(list); counts=Counter()
    records=[]
    for fn in sorted(args.folder.glob("*.jsonl.gz")):
        for line in gzip.open(fn,"rt"):
            row=json.loads(line);part=row["part"];counts[part]+=1
            table=[]
            for group,(fs,ds),he,o,mono,re,im in row["tensor"]:
                # The manuscript projects both external gauginos as lambda_a=u p_a.
                # At b=(1,0), c=(0,1) only entry (0,1) survives. Each u=(i/2)c.
                fs=tuple(map(tuple,fs));ds=tuple(map(tuple,ds))
                for word in ("ABE","EAB","BEA"):
                    for rev in (False,True):
                        col=planar(fs,ds,word,rev)
                        if not col:
                            continue
                        if args.external=="LL":
                            z=-col*complex(re[0][1],im[0][1])/4
                        else:
                            ind=args.external.index("L")
                            z=col*0.5j*complex(re[ind],im[ind])
                        key=(word,"DC" if rev else "CD",part,group,he[0]+int(args.external[0]=="L"),he[1]+int(args.external[1]=="L"),o,*mono)
                        if z:
                            sums[key].append(z)

            records.append(dict(vertices=row["vertices"],edges=row["edges"],external=row["external"],part=part))
    if args.expected is not None:
        assert sum(counts.values())==args.expected,(counts,args.expected)
    def total(vals):
        return complex(math.fsum(z.real for z in vals),math.fsum(z.imag for z in vals))
    out=[]
    for key,vals in sorted(sums.items()):
        z=total(vals)
        out.append([*key,z.real,z.imag])
    totals=defaultdict(list)
    for word,rev,part,group,b,c,o,i,j,re,im in out:
        totals[(word,rev,b,c,o,i,j)].append(complex(re,im))
    print("graphs",dict(counts))
    for key,vals in sorted(totals.items()):
        if key[4:]==(0,0,0):
            z=total(vals)
            if abs(z)>1e-10:
                print(key,z,flush=True)
    (HERE/(args.name+".json")).write_text(json.dumps(dict(counts=counts,
        columns="word order insertion forest deg1 deg2 epsilon zeta2 log_m2 real imag".split(),terms=out),indent=1)+"\n")
    with gzip.open(HERE/(args.name+"_wick.jsonl.gz"),"wt") as fout:
        for row in records:
            fout.write(json.dumps(row,separators=(",",":"))+"\n")
if __name__=="__main__":
    main()
