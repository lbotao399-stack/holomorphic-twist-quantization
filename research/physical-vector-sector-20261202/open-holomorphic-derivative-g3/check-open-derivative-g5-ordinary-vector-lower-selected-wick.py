#!/usr/bin/env python3
"""Replay selected high-valence routes with the ungrouped Wick engine."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import permutations,product
from pathlib import Path
from multiprocessing import Pool
import argparse,json
import numpy as np
import sympy as S
H=Path(__file__).resolve().parent
L=SourceFileLoader("local",str(H/"replay-open-derivative-g5-ordinary-vector-lower-local.py")).load_module()
D=L.D
B=D.B
N=5

def compute(job):
    mode,kind,s,w,rt,groups,raw=job
    mom,pol,c=D.X.settings(5)
    ext=tuple(("V",i,"CDEFG"[i]) for i in range(5))
    src=D.V.W.G.P.F.relative_sources(False)[kind]
    src=tuple(t for t in src.terms if t.order==s and len(t.slots)==s+2)
    M=D.V.W.G.P.F.R.R
    seq=[M.g3.terms if h=="c" else M.g4.terms for h in w]
    ring=D.Ring(mom,pol,c,mode=="uv")
    out=defaultdict(lambda:defaultdict(dict))
    for terms in product(src,*seq):
        slots=[]
        for t in terms:
            choices=[]
            for a,b in permutations(range(len(t.slots)),2):
                external=tuple(j for j in range(len(t.slots)) if j not in (a,b))
                if any(t.slots[j].hat or t.slots[j].f!="V" for j in external):
                    continue
                if any(j in external for j,_ in t.hat_mom):
                    continue
                choices.append((a,b,external))
            slots.append(choices)
        def visit(path):
            n=len(path)
            if n<len(terms):
                p=path[-1][0 if n==1 else 1]
                for a,b,e in slots[n]:
                    if B.can_line(terms[n-1].slots[p],terms[n].slots[a]):
                        visit(path+((a,b,e),))
                return
            if not B.can_line(terms[-1].slots[path[-1][1]],terms[0].slots[path[0][1]]):
                return
            lines=tuple(((j,path[j][0 if j==0 else 1]),(j+1,path[j+1][0]))
                        for j in range(n-1))+(((n-1,path[-1][1]),(0,path[0][1])),)
            for word in product(*(tuple(permutations(g)) for g in groups)):
                elig={(i,j):k for i,((_,_,e),w) in enumerate(zip(path,word)) for j,k in zip(e,w)}
                ring.evaluate(terms,path,lines,elig,ext,out)
        for start in slots[0]:
            visit((start,))
    conv=D.V.R.M.R.dyadic
    rec=[[r,[[e,h,k,str(conv(v))] for (e,h,k),v in values.items() if v]]
         for r,values in ring.rows.items() if any(values.values())]
    assert all(tuple(map(tuple,r))==rt for r,_ in rec)
    if mode=="raw":
        checked=L.decode(rec)==L.decode([[rt,raw]])
    else:
        one=[]
        for e,h,k,z in raw:
            x=S.sympify(z)
            if h:
                from math import factorial
                x/=2**(h//2-1)*factorial(h//2-1)
            one.append((tuple(e)+(h,),x))
        checked=L.observed_local(rec)==L.expected_local({rt:one})
    assert checked,(mode,kind,s,w,rt,rec)
    return mode,kind,s,w,rt,groups,ring.counts,len(raw)

def main():
    a=argparse.ArgumentParser()
    a.add_argument("packet",type=Path);a.add_argument("dest",type=Path)
    a.add_argument("--workers",type=int,default=2)
    a=a.parse_args()
    mom,_,_=D.X.settings(5)
    selected={("partial",1,"cccc"),("connection",1,"cccc"),
              ("partial",0,"cccq"),("connection",2,"ccc"),("partial",0,"cqq")}
    tasks=[]
    for _,kind,s,w,rows,_,_,_ in json.loads(a.packet.read_text()):
        if (kind,s,w) not in selected:
            continue
        route,row=max(rows,key=lambda pair:(sum(x[1]>0 for x in pair[1]),len(pair[1])))
        route=tuple(map(tuple,route))
        matches=[]
        for g in L.groupings(tuple(range(N)),(s,*(1 if h=="c" else 2 for h in w))):
            shifts=np.cumsum([mom[list(x)].sum(axis=0) for x in g[1:]],axis=0)
            if tuple(map(tuple,shifts))==route[1:]:matches.append(g)
        group,=matches
        tasks.extend((mode,kind,s,w,route,group,row) for mode in ("raw","uv"))
    seen=[]
    with Pool(a.workers) as pool:
        for r in pool.imap_unordered(compute,tasks,chunksize=1):
            seen.append(r)
            a.dest.write_text(json.dumps(sorted(seen),separators=(",",":"))+"\n")
            print(r,flush=True)
    assert len(seen)==2*len(selected)
if __name__=="__main__":main()
