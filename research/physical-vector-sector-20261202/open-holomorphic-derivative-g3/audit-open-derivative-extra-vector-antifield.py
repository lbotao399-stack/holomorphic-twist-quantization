#!/usr/bin/env python3
"""Additional ordinary source branches on the earlier derivative shear."""
from collections import defaultdict
from itertools import permutations,product
from importlib.machinery import SourceFileLoader
from pathlib import Path
import argparse,json
import numpy as np
d=Path(__file__).resolve().parent
W=SourceFileLoader("bb_ward",str(d/"check-bb-g2-ordinary-two-field-ward.py")).load_module()
A,B,L,M=W.A,W.B,W.L,W.M
G=A.U.G
U=A.U

class Probe(B.Ring):
    def __init__(self,mom,pol):
        super().__init__(M.Model,G.Numerator(mom))
        self.pol=pol
        self.rows=defaultdict(lambda:defaultdict(complex))
        self.n=0
        self.entries=0
        self.weights={}
    def evaluate(self,terms,legs,lines,assign,exts,results):
        ck=self.colour(terms,lines,assign,exts)
        if ck is None:return
        self.entries+=1
        if ck[1] not in self.weights:
            self.weights[ck[1]]=G.SU.R.contract(ck[1],G.COLOR,3)/3
        weight=self.weights[ck[1]]
        if weight==0:return
        self.n+=1
        layout=np.zeros((len(terms),3),dtype=int)
        for (i,_),j in assign.items():
            if i:layout[i:,j]+=1
        krt=tuple(tuple(map(int,r)) for r in layout)
        temp=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,terms,legs,lines,assign,exts,temp)
        for v0 in temp.get(ck[1],{}).items():
            (count,mon),vals=v0
            assert count==len(terms)
            if 0 not in vals:continue
            z=vals[0]
            for p in self.pol:
                z=np.tensordot(z,p,axes=(0,0))
            self.rows[krt][mon]+=float(weight)*z

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("sample",type=int)
    ap.add_argument("output",type=Path)
    args=ap.parse_args()
    s=args.sample
    p,p1,q=map(np.array,((1,s,2,2*s),(0,1,0,2),(1,-1,1,0)))
    mom=np.array((p,p1,q))
    v=np.array((1,0,0,1))
    l=np.array((0,0,1,0))
    pol_anti=-(q@q)*v+(q@v)*q
    vdl=L.v_dd_vertex()
    gg,gh=M.gaugino_gluon(),M.ghost_gluon()
    h=M.mixing()
    g3=W.g3
    g4=W.g4
    gv=np.zeros(4,complex)
    for k in (0,1):
        gv[k]=2j*q@U.jrigid(k).terms[0].tensor@v
        assert 2j*p1@U.jrigid(k).terms[0].tensor@p1==0
    sources=U.F.relative_sources(False)
    for ch,base,kinds,pol in [
        ("vector-antifield",(vdl,gg,h),("L","V","Vd"),(l,p1,pol_anti)),
        ("gluino-pair",(gg,gg),("L","V","L"),(l,p1,-gv)),
    ]:
        out=args.output/ch
        out.mkdir(parents=True,exist_ok=True)
        ex=[(x,j,"CDE"[j]) for j,x in enumerate(kinds)]
        for name,src in sources.items():
            configs=set()
            for extra in ((),(g3,),(g4,),(gg,),(gh,)):
                if sum(v.order for v in base+extra)>3:continue
                configs.update(permutations(base+extra))
            for vs in sorted(configs,key=lambda seq:tuple(v.name for v in seq)):
                key="-".join([name,*(v.name for v in vs)])
                dest=out/(key+".json")
                if dest.exists(): continue
                r=Probe(mom,pol)
                r.run(src,vs,ex,order=3)
                rows=[]
                for routing,t in r.rows.items():
                    d=[[k,str(L.num(x))] for k,x in t.items() if abs(x)>1e-10]
                    if d:
                        rows.append([routing,d])
                t=dest.with_suffix(".tmp");t.write_text(json.dumps(rows)+"\n");t.replace(dest)
                print(ch,key,r.n,len(rows),sum(len(r[1]) for r in rows),r.entries,flush=True)
if __name__=="__main__":
    main()
