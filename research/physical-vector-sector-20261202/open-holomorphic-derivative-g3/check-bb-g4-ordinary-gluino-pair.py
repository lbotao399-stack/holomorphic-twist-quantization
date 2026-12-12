#!/usr/bin/env python3
"""Ordinary two-gluino source family, with one gluino sewn to a vector."""
import argparse,hashlib,json
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import numpy as np
import sympy as S
d=Path(__file__).resolve().parent
T=SourceFileLoader("projected_wick",str(d/"check-bb-g4-ordinary-antifield-transverse.py")).load_module()
C,B,L,M,F=T.C,T.B,T.L,T.M,T.F

def vertices(q,v):
    # The second Majorana slot is varied, after the surviving odd external gluino.
    out=np.zeros(4,complex)
    for j in (0,1):out[j]=-2j*q@C.A.U.jrigid(j).terms[0].tensor@v
    return out

class Two(T.Ring):
    def __init__(self,mom,pol,ext,probe,hat=False):
        super().__init__(mom,pol,ext,"two-gluino",probe)
        self.local=hat
        if hat:self.E=B.Engine(len(mom),0)
        self.n=len(mom)
        self.pole=self.hatfin=0j
    def spin(self,v,ext,projected):
        for f,i,c in ext:
            if f=="L" or (not projected and f=="V"):
                if not np.ndim(v):
                    assert not v
                    return v
                v=np.tensordot(v,self.pol[i],axes=(0,0))
        assert not np.ndim(v)
        return v
    def evaluate(self,terms,legs,lines,assign,ext,res):
        ck=self.colour(terms,lines,assign,ext)
        if ck is None:return
        key=ck[1]
        if key not in self.colors:self.colors[key]=C.weights(key,self.n)[self.num]
        weight=self.colors[key]
        if not weight:return
        array=np.zeros((len(terms),self.n),dtype=int)
        for (i,_),j in assign.items():
            if i:array[i:,ext[j][1]]+=1
        route=tuple(sorted(tuple(map(int,r)) for r in array@self.mom))
        if len(set(route))<2:return
        ee=[("X" if f=="V" else f,j,c) for f,j,c in ext]
        proj=self.projected(terms,assign)
        s=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,proj,legs,lines,assign,ee,s)
        x=s.get(key,{})
        if self.check<4:
            u=defaultdict(lambda:defaultdict(dict))
            B.Ring.evaluate(self,terms,legs,lines,assign,ext,u)
            y=u.get(key,{})
            for p in x.keys()|y.keys():
                for n in x.get(p,{}).keys()|y.get(p,{}).keys():
                    a=self.spin(x.get(p,{}).get(n,0),ext,True)
                    b=self.spin(y.get(p,{}).get(n,0),ext,False)
                    # Local angular weights contain 1/6, 1/24, etc.; compare
                    # their exact reconstructed rationals after contraction.
                    assert (L.num(a)==L.num(b) if self.local else a==b),(p,n,a,b)
            self.check+=1
        self.sites+=1
        for k,vals in x.items():
            if self.local:
                assert k==self.E.zero_e
                self.pole+=weight*self.spin(vals.get(0,0),ext,True)
                self.hatfin-=2*weight*self.spin(vals.get(1,0),ext,True)
            else:
                length,p=k
                assert length==len(route)
                self.rows[route][p]+=weight*self.spin(vals.get(0,0),ext,True)

def compute(mom,pol,slot,probe,hat=False):
    n=len(mom)
    active=[0,slot]+[j for j in range(1,n) if j!=slot]
    pol=np.array(pol,dtype=complex)
    pol[slot]=vertices(mom[slot],pol[slot])
    raw=T.empty()
    sites=checks=0
    pole=hatfin=0
    for family,src,seq,ext in C.census(n):
        if family!="gluino-pair":continue
        ext=[(f,j,C.SYMBOLS[j]) for (f,_,_),j in zip(ext,active)]
        r=Two(mom,pol,ext,probe,hat)
        r.run(src if hat else T.select(src),seq if hat else tuple(map(T.select,seq)),ext,order=n)
        T.add(raw,r.rows)
        sites+=r.sites
        checks+=r.check
        pole+=r.pole
        hatfin+=r.hatfin
        if r.sites:print("Wick",n,slot,hat,[v.name for v in seq],r.sites,r.check,flush=True)
    result={"wick_assignments":sites,"full_tensor_replays":checks}
    if hat:result.update({"pole":str(L.num(pole)),"explicit_hat_finite":str(L.num(hatfin))})
    return raw,result

def exact_raw(raw):
    return [(r,[(k,str(L.num(z))) for k,z in sorted(v.items()) if z])
            for r,v in sorted(raw.items()) if any(v.values())]

def calibration():
    G=SourceFileLoader("g3",str(d/"check-bb-g3-ordinary-upper-finite.py")).load_module()
    mom=np.array(((1,0,2,0),(0,1,0,1),(1,-1,1,0)))
    pol=np.array(((0,0,1,0),(1,0,0,1),(0,1,1,-1)))
    seen=[]
    for slot in (1,2):
        new,rec=compute(mom,pol,slot,0)
        past=T.empty()
        for fam,src,seq,ext in G.C.C.census(3):
            if fam!="gluino-pair":continue
            mm,pp,sign=list(G.C.partners(fam,mom,tuple(pol[1:]),pol[0]))[slot-1]
            old=G.All(ext,mm,pp,sign)
            old.run(src,seq,ext,order=3)
            for rt,row in old.rows.items():
                actual=tuple(sorted(tuple(map(int,x)) for x in np.array(rt)@mm))
                for k,z in row.items():past[actual][k]+=z
        assert exact_raw(new)==exact_raw(past),slot
        count=sum(len(row) for _,row in exact_raw(new))
        assert count>0
        seen.append({"slot":slot,"nonzero_coefficients":count})
    (d/"out/bb-g4-gluino-g3-calibration.json").write_text(json.dumps(seen,indent=1)+"\n")
    print("Exact g3 calibration with unspecialized exterior tensors and physical color order:",seen,flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--stage",choices=("raw","hat","reduce","calibrate"),required=True)
    p.add_argument("--slot",type=int,choices=(1,2,3),default=1)
    p.add_argument("--probe",type=int,choices=(0,1,2),default=0)
    a=p.parse_args()
    if a.stage=="calibrate":
        calibration()
        return
    path=d/"out"/f"bb-g4-gluino-pair-{a.slot}-{a.probe}"
    rawfile=path.with_suffix(".raw.json")
    if a.stage in ("raw","hat"):
        raw,rec=compute(T.MOM,T.POL,a.slot,a.probe,a.stage=="hat")
        if a.stage=="hat":
            assert S.sympify(rec["pole"])==S.sympify(rec["explicit_hat_finite"])==0
        else:
            order=exact_raw(raw)
            assert order and all(len(set(r))==len(r) for r,_ in order)
            # With no shift mixing this family has no doubled soft route.
            rawfile.write_text(json.dumps(order,indent=1)+"\n")
            rec.update({"routes":len(order),"monomials":sum(len(x) for _,x in order),
                        "sha256":hashlib.sha256(rawfile.read_bytes()).hexdigest()})
        path.with_suffix(".hat.json" if a.stage=="hat" else ".wick.json").write_text(json.dumps(rec,indent=1)+"\n")
        print("Result",a.slot,a.probe,a.stage,rec,flush=True)
        return
    data=json.loads(rawfile.read_text())
    receipt=json.loads(path.with_suffix(".wick.json").read_text())
    assert receipt["sha256"]==hashlib.sha256(rawfile.read_bytes()).hexdigest()
    stage=path.with_suffix(".routes.jsonl")
    if not stage.exists():stage.write_text(json.dumps(receipt)+"\n")
    rows=[json.loads(x) for x in stage.read_text().splitlines()]
    assert rows[0]==receipt and len(rows)-1<=len(data)
    total=[0,0]
    with stage.open("a",buffering=1) as f:
        for i,(rt,poly) in enumerate(data):
            if i+1<len(rows):
                r,x=rows[i+1]
                assert r==rt
                v=list(map(S.sympify,x))
            else:
                v=F.reduce(tuple(map(tuple,rt)),[(tuple(k),x) for k,x in poly])
                assert v[0]==0,(rt,v[0])
                f.write(json.dumps([rt,list(map(str,v))])+"\n")
                print("Integrated route",i+1,"of",len(data),"pole",v[0],flush=True)
            for j in range(2):total[j]+=v[j]
    pole,fin=map(S.expand,total)
    assert pole==fin.coeff(F.LOG)==0
    final={"slot":a.slot,"probe":a.probe,"pole":str(pole),"finite":str(fin)}
    path.with_suffix(".json").write_text(json.dumps(final,indent=1)+"\n")
    print("Finished rank-three gluino pair slot",a.slot,"boxes",sum(z.name.startswith("box_") for z in fin.free_symbols),
          "triangles",sum(z.name.startswith("triangle_") for z in fin.free_symbols),flush=True)
if __name__=="__main__":main()
