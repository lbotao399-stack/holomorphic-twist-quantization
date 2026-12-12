#!/usr/bin/env python3
"""Probe the cubic Majorana Euler action applied at the order-zero source."""
from argparse import ArgumentParser
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from functools import lru_cache
from hashlib import sha256
from itertools import combinations,permutations,product
from multiprocessing import Pool
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n.replace("-","_"),str(H/(n+".py"))).load_module()
A=load("audit-open-derivative-source-endpoint-tree")
W=A.W
B=W.J.B
U=load("check-open-derivative-g5-gauge-repeated-pentagon-cuts")

def linear_source(family):
    raw = A.sources(family == "Euler-linear", 1)
    out=[]
    for t in raw:
        if t.hat_mom or any(x.hat for x in t.slots):continue
        species = "D" if family == "Euler-linear" else "V"
        for j,slot in enumerate(t.slots):
            if slot.f!=species:continue
            slots=list(t.slots)
            slots[j]=B.Slot("L",slot.col)
            if species=="V":
                axes=sum(x.axis() for x in t.slots[:j])
                z=np.moveaxis(np.tensordot(A.QV.T,t.tensor,axes=(1,axes)),0,axes)
                mom=list(t.mom_slots)
            else:
                axes=sum(x.axis() for x in t.slots[:j])
                # D is the fixed minus component without a spin axis.
                assert not slot.axis()
                z=np.multiply.outer(1j*A.SIG[:,1,:].T,t.tensor)
                z=np.moveaxis(z,(0,1),(axes,sum(x.axis() for x in slots)))
                mom=[j,*t.mom_slots]
            out.append(B.Term(slots,z,mom,[],[("c",j,[])],list(t.colour),
                              name=family,order=1))
    return B.Vertex(family,out,0)

def explicit_source():
    out=[]
    for t in A.sources(True,0):
        assert len(t.slots)==2 and [x.f for x in t.slots].count("D")==1
        d=next(i for i,x in enumerate(t.slots) if x.f=="D")
        v=1-d
        slots=[B.Slot("L","_endpoint_gluino"),B.Slot("V","_endpoint_vector"),B.Slot("V",t.slots[v].col)]
        coef=np.multiply.outer(A.SIG[:,1,:].T,t.tensor)
        colors=[*t.colour,(t.slots[d].col,"_endpoint_vector","_endpoint_gluino")]
        for ms in product(*( (0,1) if q==d else (2,) for q in t.mom_slots)):
            out.append(B.Term(slots,coef,ms,[],[("c",0,[])],colors,
                              name="cubic_majorana_euler_at_source",order=1))
    return B.Vertex("cubic Majorana Euler at the source",out,0)

def work(payload):
    family,word,targets=payload
    vertices,rigid=W.C.vertices_and_source("rigid")
    if family=="rigid":
        src=B.Vertex(rigid.name,[x for x in rigid.terms if x.order==1 and len(x.slots)==3],0)
    elif family=="Euler-cubic":src=explicit_source()
    else:src=linear_source(family)
    def strip(v):
        return B.Vertex(v.name,[t for t in v.terms if not t.hat_mom and not any(x.hat for x in t.slots)],v.order)
    src=strip(src)
    seq=tuple(strip(vertices[x]) for x in word)
    mom,pol,col=W.C.settings(5,False)
    ext=[("L" if i==0 else "V",i,l) for i,l in enumerate("CDEFG")]
    @lru_cache(None)
    def target_route(r):
        return any(U.T.label(v) in targets for v in combinations(r,4))
    class Target(W.C.R.R):
        def evaluate(self,terms,legs,lines,assign,ext,res):
            if not any(v==0 and loc[0]==0 for loc,v in assign.items()):return
            shifts=np.zeros((len(terms),4),dtype=int)
            for (i,_),j in assign.items():
                if i:shifts[i:]+=self.mom[j]
            r=tuple(map(tuple,shifts.tolist()))
            if not target_route(r):return
            super().evaluate(terms,legs,lines,assign,ext,res)
    engine=Target(mom,pol,col,False)
    W.SourceFileLoader("fast_euler",str(H/"shard-open-derivative-g5-gaugino-antifield.py")).load_module().PrefixBarred.run(
        engine,src,seq,ext,order=5)
    rows=[]
    for r,terms in engine.rows.items():
        assert len(set(r))==len(r)
        # Cut coefficients depend only on the barred numerators.
        for chosen in combinations(r,4):
            name=U.T.label(chosen)
            if name not in targets:continue
            poly={e:W.J.dyadic(z) for (e,h,t),z in terms.items() if h==t==0 and z}
            if not poly:continue
            val=U.coefficient(r,chosen,poly)
            rows.append([name,r,chosen,str(val)])
    return [family,word,engine.sites,rows]

def smoke():
    mom,pol,col=W.C.settings(5,False)
    t=[x for x in W.C.vertices_and_source("rigid")[1].terms if x.order==1 and len(x.slots)==3]
    variations=[linear_source("linear-vector"),linear_source("Euler-linear"),explicit_source()]
    for j,k in combinations(range(1,5),2):
        for colors in product((1,2,3),repeat=3):
            args=("LVV",(mom[0],mom[j],mom[k]),(pol[0],pol[j],pol[k]),colors,tuple(col[:2]))
            z=[A.vertex(v.terms,*args) for v in variations]
            assert sum(z)==A.vertex(t,*args),(j,k,colors,z,A.vertex(t,*args))
    print("Endpoint tensor comparison passed",flush=True)

def main():
    smoke()
    p=ArgumentParser()
    for n in ("routing","out"):p.add_argument(n,type=Path)
    p.add_argument("--workers",type=int,default=4)
    p.add_argument("--journal",type=Path)
    a=p.parse_args()
    r=json.loads(a.routing.read_text())
    targets=set(r)
    assert len(targets)==4
    words=[("3g",)*4,*sorted(set(permutations(("3g","3g","4g"))))]
    families=("linear-vector", "Euler-linear", "Euler-cubic", "rigid")
    sig=sha256(a.routing.read_bytes()+b"endpoint-source-all-exterior-colors-pinned-v1").hexdigest()
    bank={}
    if a.journal and a.journal.exists():
        for line in a.journal.read_text().splitlines():
            h,row=json.loads(line);key=(row[0],tuple(row[1]))
            assert h==sig and key not in bank
            bank[key]=row
    with Pool(a.workers) as pool:
        jobs=[(f,w,targets) for f in families for w in words if (f,w) not in bank]
        for row in pool.imap_unordered(work,jobs):
            f,w,sites,values=row
            bank[f,w]=row
            if a.journal:
                with a.journal.open("a",buffering=1) as file:
                    file.write(json.dumps([sig,row],separators=(",",":"))+"\n")
            print(f,w,sites,len(values),flush=True)
    iters=[bank[(f,w)] for f in families for w in words]
    total=defaultdict(lambda:defaultdict(lambda:S.S.Zero))
    for f,w,sites,values in iters:
        for name,route,cut,z in values:
            total[name][f]+=S.sympify(z)
    rows={}
    for key in sorted(targets):
        rec={f:-S.expand(total[key][f])/4 for f in families}
        defect=S.expand(sum(rec[f] for f in families[:-1])-rec["rigid"])
        assert defect==0,(key,defect)
        rows[key]={f:str(v) for f,v in rec.items()}
        rows[key]["source_variation_minus_rigid"]=str(defect)
        rows[key]["relative_to_recorded_ordinary_coefficient"]=str(S.expand(rec["rigid"]+S.sympify(r[key]["literal_ward_coefficient"])))
    a.out.write_text(json.dumps({"cases":rows,"rows":iters},indent=1)+"\n")
    print(rows,flush=True)

if __name__=="__main__":
    main()
