#!/usr/bin/env python3
"""Independent unpruned Wick and direct parameter controls on lower mixed topologies."""
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
from multiprocessing import Pool
import argparse,json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
L=load("replay-open-derivative-g5-ordinary-mixed-lower")
P=load("check-open-derivative-g5-ordinary-mixed-lower-parameter")
A=load("fast-open-derivative-g5-mixed-upper-laurent")
A.install()
F=A.F

def work(old):
    ch,j,w,h,_,rows=old
    n=L.raw(5,ch,j,False,w,prune=False)
    checked=L.compare_barred(old,n)
    r,ts=max(rows,key=lambda x:len(x[1]))
    terms=tuple((tuple(e),S.sympify(z)) for e,hr,t,z in ts)
    r=tuple(map(tuple,r))
    assert all(hr==t==0 for _,hr,t,_ in ts)
    pole,finite=F.reduce(r,terms)
    assert not pole and not finite.coeff(F.LOG)
    return {"channel":ch,"slot":j,"word":w,"route":r,"numerator":[[e,str(z)] for e,z in terms],
            "unpruned_wick_checks":checked,"pole":"0","finite":str(finite),
            "masters":{k.name:F.MASTER[k] for k in finite.free_symbols if k in F.MASTER}}

def main():
    a=argparse.ArgumentParser()
    a.add_argument("journal",type=Path);a.add_argument("dest",type=Path)
    a.add_argument("--workers",type=int,default=2)
    a.add_argument("--vector-controls",action="store_true")
    b=a.parse_args()
    if b.vector_controls:
        for word in ("dmf/connection","dmfq/connection","dccmf/partial"):
            for j in range(1,5):
                assert L.admissible(5,"vector-antifield",word)
                r=L.raw(5,"vector-antifield",j,False,word)
                if r[5]:break
            else:raise AssertionError(word)
            item=work(r)
            item["raw_sha256"]=sha256(json.dumps(r,separators=(",",":")).encode()).hexdigest()
            audit(item,b.dest)
        return
    text=b.journal.read_bytes()
    picked={}
    for s in text.splitlines():
        try:h,r=json.loads(s)
        except ValueError:continue
        if not r[5]:continue
        ch,j,w,_,n,rs=r
        size=len(rs[0][0])
        key=(ch,size,'q' in w,w.split('/')[1])
        if key not in picked or n<picked[key][4]:picked[key]=r
    selected=[r for k,r in sorted(picked.items()) if k[0]=='antighost' and k in
              {('antighost',4,False,'connection'),('antighost',5,True,'connection'),
               ('antighost',6,False,'partial')}]
    assert len(selected)>=2,list(picked)
    with Pool(b.workers) as pool:
        for item in pool.imap_unordered(work,selected):
            item['raw_sha256']=sha256(text).hexdigest()
            audit(item,b.dest)

def audit(item,dest):
    n=len(item['route'])
    cp=dest.with_name(dest.name+f'-{n}-certificate.json')
    cp.write_text(json.dumps(item,indent=1)+'\n')
    P.audit(item,[8,12,18] if n<6 else [6,10,15],
            dest.with_name(dest.name+f'-{n}-audit.json'),28)

if __name__=="__main__":main()
