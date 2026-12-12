#!/usr/bin/env python3
"""Unexpanded barred integrands for a nonexceptional SU(3) Ward sample."""
import argparse
from collections import defaultdict
import importlib.util
import json
from pathlib import Path
import numpy as np

d=Path(__file__).resolve().parent
def local(name):
    spec=importlib.util.spec_from_file_location(name,d/f"{name}.py")
    out=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(out)
    return out

SU=local("check-open-derivative-su3-single-longitudinal")
VV=local("replay-open-derivative-incoming-vector")
A,L,B=VV.A,VV.L,VV.A.B
# Each nonempty sum is nonzero in both samples. The Gram matrix has rank 3.
SAMPLES=[
    ((1,0,2,0),(0,1,0,2),(1,-1,1,0)),
    ((1,2,0,1),(-1,1,2,0),(0,1,-1,2)),
]
COLOR=(3,8,2,1,8)
LS=np.array([0,0,1,0],dtype=complex)
VS=np.array([1,0,0,1],dtype=complex)

class Numerator(B.Engine):
    def __init__(self, exterior):
        super().__init__(len(exterior),0)
        self.exterior=exterior

    def momvec(self,mom,axis):
        rate,cs=mom
        poly=super().momvec((rate,[0]*self.NE),axis)
        shift=np.array(cs)@self.exterior
        if np.any(shift):
            poly.t[(0,self.zero_k,self.zero_e)]=shift
        return poly

    def inv_sq(self,mom):
        # The individual routing labels are retained by Ring.evaluate.
        return B.PT([], {(1,self.zero_k,self.zero_e):np.array(1.)})

    def uv(self,tensor,hat_rank):
        if hat_rank:
            return {}
        return {(m,k):v for (m,k,ee),v in tensor.t.items() if ee==self.zero_e}

class Ring(B.Ring):
    def __init__(self, ext, kinematics, mode):
        super().__init__(A.MD.Model,Numerator(kinematics))
        self.mode=mode
        self.ext=ext
        self.kinematics=kinematics
        self.data={}
        self.phase=1
        first=LS
        if mode in ("partial","connection"):
            first=-2*(L.MINV@np.array([LS[2],LS[3],0,0]))
        elif mode=="antifield":
            q=L.A4@kinematics[0]
            self.phase=q[1]*LS[2]-q[0]*LS[3]
        self.polar=(first,kinematics[1],VS)

    def evaluate(self,terms,legs,lines,assign,externals,results):
        ck=self.colour(terms,lines,assign,externals)
        if ck is None:
            return
        wt=SU.R.contract(ck[1],COLOR,3)/3
        if not wt:
            return
        routes=np.zeros((len(terms),3),dtype=int)
        for (vertex,_),leg in assign.items():
            if vertex:
                routes[vertex:,leg]+=1
        layout=tuple(tuple(map(int,row)) for row in routes)
        label=(tuple(t.name for t in terms),tuple(sorted((leg,vertex) for (vertex,_),leg in assign.items())))
        temp=defaultdict(lambda:defaultdict(dict))
        super().evaluate(terms,legs,lines,assign,externals,temp)
        pols=[self.polar[j] for j,(f,_,_) in enumerate(self.ext) if f in ("V","L")]
        if layout not in self.data:
            self.data[layout]={}
        poly=self.data[layout].setdefault(label,defaultdict(complex))
        for color,values in temp.items():
            assert color==ck[1]
            for (m,k),val in values.items():
                assert m==len(routes)
                if 0 not in val:
                    continue
                a=val[0]
                for v in pols:
                    a=np.tensordot(a,v,axes=(0,0))
                poly[k]+=a*float(wt)*self.phase

def configs(part):
    if part in ("plain","connection"):
        localname="partial" if part=="plain" else part
        ext=[("V",j,c) for j,c in enumerate("CDE")]
        src=A.relative_sources(False)[localname]
        return ext,[(src,s) for s in VV.L.sequences(tuple(map(A.barred,(A.R.R.g3,A.R.R.g4))),3)]
    raise ValueError(part)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("part",choices=("plain","connection"))
    p.add_argument("sample",type=int,choices=(0,1))
    p.add_argument("output",type=Path)
    p.add_argument("--sequence",required=True)
    args=p.parse_args()
    mom=np.array(SAMPLES[args.sample])
    ext,rows=configs(args.part)
    n=0
    data=[]
    for src,seq in rows:
        if "|".join(v.name for v in seq)!=args.sequence:
            continue
        n+=1
        ring=Ring(ext,mom,"partial" if args.part=="plain" else args.part)
        ring.run(src,seq,ext,order=3)
        for routing,graphs in sorted(ring.data.items()):
            for (names,placement),tensor in sorted(graphs.items()):
                terms=[[list(k),str(L.num(v))] for k,v in sorted(tensor.items()) if abs(v)>1e-12]
                if terms:
                    data.append([routing,names,placement,terms])
    assert n==1
    args.output.write_text(json.dumps(data,indent=0)+"\n")
    print(args.part,args.sequence,args.sample,len(data),sum(len(r[3]) for r in data))

if __name__=="__main__":
    main()
