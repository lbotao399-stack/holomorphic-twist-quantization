#!/usr/bin/env python3
"""Direct ordinary bb vector-antifield and antighost partner on a rank-three probe."""
from collections import defaultdict
from itertools import product,permutations
from importlib.machinery import SourceFileLoader
from pathlib import Path
import argparse,hashlib,json
import numpy as np
import sympy as S
d=Path(__file__).resolve().parent
C=SourceFileLoader("census4",str(d/"audit-bb-higher-ordinary-color.py")).load_module()
F=SourceFileLoader("five_masters",str(d/"bmhv-five-route-master-probe.py")).load_module()
A,B,L,M=C.A,C.B,C.L,C.M
B.HAS_AXIS["X"]=False
B.PARITY["X"]=0
B.HAS_AXIS["Xd"]=False
B.PARITY["Xd"]=1

MOM=np.array(((1,0,0,0),(0,1,0,0),(0,0,1,0),(1,2,3,0)))
POL=np.array(((0,0,1,0),(1,1,0,1),(0,1,1,-1),(1,0,1,1)))
COLORS=(1,1,2,2)

def empty():
    return defaultdict(lambda:defaultdict(complex))

class Ring(B.Ring):
    def __init__(self,mom,pol,ext,mode,num):
        super().__init__(M.Model,A.U.G.Numerator(mom))
        self.mom,self.pol,self.ext=mom,pol,ext
        self.rows,self.check=empty(),0
        self.tensors,self.colors={},{}
        self.num,self.mode=num,mode
        self.sites=0
    def run(self,src,seq,ext,order=4):
        # Same oriented ring choices as Ring.run, pruning impossible lines
        # before proceeding to the next vertex instead of after Cartesian expansion.
        res=defaultdict(lambda:defaultdict(dict))
        for terms in product(*(v.terms for v in (src,*seq))):
            if sum(t.order for t in terms)+sum(v.order for v in seq)!=order:
                continue
            choices=[tuple(permutations(range(len(t.slots)),2)) for t in terms]
            def visit(path):
                n=len(path)
                if n<len(terms):
                    prev=path[-1][0 if n==1 else 1]
                    for a,b in choices[n]:
                        if B.can_line(terms[n-1].slots[prev],terms[n].slots[a]):
                            visit(path+((a,b),))
                    return
                if not B.can_line(terms[-1].slots[path[-1][1]],terms[0].slots[path[0][1]]):
                    return
                lines=[((j,path[j][0 if j==0 else 1]),(j+1,path[j+1][0]))
                       for j in range(n-1)]
                lines.append(((n-1,path[-1][1]),(0,path[0][1])))
                ex=[(j,k) for j,t in enumerate(terms) for k in range(len(t.slots)) if k not in path[j]]
                if any(terms[j].slots[k].hat for j,k in ex):return
                f=[terms[j].slots[k].f for j,k in ex]
                if sorted(f)!=sorted(t[0] for t in ext):return
                for p in permutations(range(len(ext))):
                    if all(x==ext[k][0] for x,k in zip(f,p)):
                        self.evaluate(terms,path,lines,dict(zip(ex,p)),ext,res)
            for start in choices[0]:visit((start,))
        return res
    def projected(self,terms,assign):
        ts=[]
        for j,t in enumerate(terms):
            by={i:k for (v,i),k in assign.items()
                if v==j and t.slots[i].f in ("V","Vd")}
            if not by:
                ts.append(t)
                continue
            cache=(t,tuple(sorted(by.items())))
            if cache not in self.tensors:
                a=t.tensor
                for i in sorted(by,reverse=True):
                    axis=sum(x.axis() for x in t.slots[:i])
                    a=np.tensordot(a,self.pol[self.ext[by[i]][1]],axes=(axis,0))
                slots=[B.Slot("Xd" if x.f=="Vd" else "X",x.col,x.hat,x.label)
                       if i in by else x for i,x in enumerate(t.slots)]
                self.tensors[cache]=B.Term(slots,a,t.mom_slots,t.hat_mom,t.bilinears,
                                           t.colour,t.name,t.order)
            ts.append(self.tensors.get(cache))
        return tuple(ts)
    def evaluate(self,terms,legs,lines,assign,ext,res):
        if any(x.hat for t in terms for x in t.slots) or any(t.hat_mom for t in terms):
            return
        cs=self.colour(terms,lines,assign,ext)
        if cs is None:return
        ck=cs[1]
        if ck not in self.colors:self.colors[ck]=C.weights(ck,4)[self.num]
        w=self.colors[ck]
        if not w:return
        ra=np.zeros((len(terms),4),dtype=int)
        for (j,_),i in assign.items():
            if j:ra[j:]+=np.eye(4,dtype=int)[ext[i][1]]
        r=tuple(sorted(tuple(map(int,x)) for x in ra@self.mom))
        if len(set(r))<2:return
        temp=defaultdict(lambda:defaultdict(dict))
        project=self.projected(terms,assign)
        ee=[("Xd" if f=="Vd" else "X" if f=="V" else f,j,c) for f,j,c in ext]
        super().evaluate(project,legs,lines,assign,ee,temp)
        x=temp.get(ck,{})
        if self.check<4:
            slow=defaultdict(lambda:defaultdict(dict))
            super().evaluate(terms,legs,lines,assign,ext,slow)
            y=slow.get(ck,{})
            for k in x.keys()|y.keys():
                original=np.asarray(y.get(k,{}).get(0,0))
                if original.ndim:
                    for f,j,c in ext:
                        if f in ("V","Vd","L"):
                            original=np.tensordot(original,self.pol[j],axes=(0,0))
                fast=x.get(k,{}).get(0,0)
                if np.ndim(fast):fast=np.tensordot(fast,self.pol[0],axes=(0,0))
                assert original==fast,(k,original,fast)
            self.check+=1
        self.sites+=1
        for (length,k),vv in x.items():
            assert length==len(r)
            v=vv.get(0,0)
            if np.ndim(v):v=np.tensordot(v,self.pol[0],axes=(0,0))
            self.rows[r][k]+=w*v

def add(a,b):
    for r,row in b.items():
        for k,z in row.items():
            a[r][k]+=z

def select(v):
    return B.Vertex(v.name,[t for t in v.terms if not t.hat_mom and not any(x.hat for x in t.slots)],v.order)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--slot",type=int,default=1,choices=(1,2,3))
    p.add_argument("--probe",type=int,default=0,choices=(0,1,2))
    p.add_argument("--resume",action="store_true",help="Reuse locally saved numerator and exact route coefficients")
    args=p.parse_args()
    m=MOM[args.slot]
    pp=POL.copy()
    pp[args.slot]=-(m@m)*POL[args.slot]+m*(m@POL[args.slot])
    assert m@pp[args.slot]==0
    prefix=d/"out"/f"bb-g4-transverse-anti-{args.slot}-{args.probe}"
    rp=prefix.with_suffix(".raw.json")
    mp=prefix.with_suffix(".wick.json")
    cp=prefix.with_suffix(".routes.jsonl")
    if args.resume and rp.is_file() and mp.is_file():
        info=json.loads(mp.read_text())
        assert info["sha256"]==hashlib.sha256(rp.read_bytes()).hexdigest()
        sites=info["sites"]
    else:
        raw=empty()
        sites=0
        for fam,src,seq,ext in C.census(4):
            if fam!="vector-antifield":continue
            active=[0,args.slot]+[j for j in range(1,4) if j!=args.slot]
            ext=[(f,j,C.SYMBOLS[j]) for (f,_,_),j in zip(ext,active)]
            ring=Ring(MOM,pp,ext,fam,args.probe)
            ring.run(select(src),tuple(map(select,seq)),ext,order=4)
            add(raw,ring.rows)
            sites+=ring.sites
            if ring.sites:
                print([x.name for x in seq],ring.sites,"routes",len(ring.rows),"tensor replays",ring.check,flush=True)
        assert raw
        raw={r:{k:L.num(z) for k,z in row.items() if z} for r,row in raw.items()}
        terms=[(r,[(k,str(z)) for k,z in sorted(row.items())]) for r,row in sorted(raw.items()) if row]
        rp.write_text(json.dumps(terms,indent=1)+"\n")
        info={"sites":sites,"sha256":hashlib.sha256(rp.read_bytes()).hexdigest()}
        mp.write_text(json.dumps(info)+"\n")
    data=json.loads(rp.read_text())
    if not args.resume or not cp.exists():
        cp.write_text(json.dumps(info)+"\n")
    rows=[json.loads(m) for m in cp.read_text().splitlines()]
    assert rows[0]==info and len(rows)-1<=len(data)
    out={"slot":args.slot,"probe":args.probe,"wick_assignments":sites}
    coeff=[0,0]
    with cp.open("a", buffering=1) as fh:
        for i,(r,row) in enumerate(data):
            routes=tuple(map(tuple,r))
            if i+1<len(rows):
                rr,x=rows[i+1]
                assert rr==r,(i,rr,r)
                x=tuple(map(S.sympify,x))
            else:
                x=F.reduce(routes,[(tuple(k),v) for k,v in row])
                fh.write(json.dumps([r,list(map(str,x))])+"\n")
                print("reduced",r,"numerator coefficients",len(row),"pole",x[0],flush=True)
            for j in range(2):coeff[j]+=x[j]
    pole,finite=map(S.expand,coeff)
    assert S.expand(finite.coeff(F.LOG)-pole)==0
    out.update({"routes":len(data),"pole":str(pole),"finite":str(finite)})
    prefix.with_suffix(".json").write_text(json.dumps(out,indent=1)+"\n")
    print("transverse vector-antifield barred result",out,flush=True)
if __name__=="__main__":main()
