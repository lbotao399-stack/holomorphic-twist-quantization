#!/usr/bin/env python3
"""Full ordinary barred upper source contribution at a three-field bb Ward probe."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import argparse,json
import numpy as np
import sympy as S
root=Path(__file__).resolve().parent
C=SourceFileLoader("bb_box_check",str(root/"check-bb-g3-ordinary-box-cut.py")).load_module()
F=SourceFileLoader("bb_finite_masters",str(root/"bmhv-routed-finite-masters.py")).load_module()
A,B,L,M=C.A,C.B,C.L,C.M

class All(C.CutRing):
    def evaluate(self,terms,legs,lines,assign,exts,results):
        route=np.zeros((len(terms),3),dtype=int)
        for (v,_),j in assign.items():
            if v:route[v:,j]+=1
        route=tuple(tuple(map(int,r)) for r in route)
        self.count[len(set(route))]+=1
        if len(set(route))<2:return
        item=self.colour(terms,lines,assign,exts)
        if item is None:return
        kcol=item[1]
        wt=self.sign*C.C.weights(kcol,3)[0]
        if not wt:return
        scratch=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,terms,legs,lines,assign,exts,scratch)
        for (length,key),vals in scratch.get(kcol,{}).items():
            assert length==len(route)
            if 0 not in vals:continue
            v=vals[0]
            for p in self.pol:v=np.tensordot(v,p,axes=(0,0))
            self.rows[route][key]+=v*wt

def main():
    p=argparse.ArgumentParser()
    p.add_argument("dest",type=Path)
    p.add_argument("--sample",type=int,default=0,choices=(0,1))
    p.add_argument("--spin",type=int,default=0,choices=(0,1))
    args=p.parse_args()
    m=np.array((((1,0,2,0),(0,1,0,1),(1,-1,1,0)),
                ((1,2,0,1),(-1,1,2,0),(0,1,-1,2)))[args.sample])
    v=(np.array((1,0,0,1)),np.array((0,1,1,-1)))
    l=np.eye(4,dtype=int)[2+args.spin]
    raw=defaultdict(lambda:defaultdict(lambda:defaultdict(complex)))
    for name,src,seq,ext in C.C.census(3):
        for mm,pol,sgn in C.partners(name,m,v,l):
            ring=All(ext,mm,pol,sgn)
            ring.run(src,seq,ext,order=3)
            for rt,row in ring.rows.items():
                actual=tuple(tuple(map(int,x)) for x in np.array(rt)@mm)
                canonical=tuple(sorted(actual))
                for k,z in row.items():
                    raw[name][canonical][k]+=z
    out={}
    total=[0,0]
    for name,tab in raw.items():
        sums=[0,0]
        for rt,row in tab.items():
            poly=[(k,str(L.num(v))) for k,v in sorted(row.items()) if v!=0]
            vals=F.reduce(rt,poly)
            for i,x in enumerate(vals):sums[i]+=x
        sums=list(map(S.expand,sums))
        for i,x in enumerate(sums):total[i]+=x
        out[name]={"routes":len(tab),"pole":str(sums[0]),"finite":str(sums[1])}
        print(name,out[name],flush=True)
    total=list(map(S.expand,total))
    assert not any(str(k).startswith("box_") for v in total for k in v.free_symbols)
    out["total"]={"pole":str(total[0]),"finite":str(total[1])}
    print("total",out["total"],flush=True)
    args.dest.parent.mkdir(parents=True,exist_ok=True)
    args.dest.write_text(json.dumps(out,indent=2)+"\n")
if __name__=="__main__":
    main()
