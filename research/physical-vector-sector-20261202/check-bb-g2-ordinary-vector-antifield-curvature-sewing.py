#!/usr/bin/env python3
"""Compute the projected vector-antifield ordinary source partner."""
from argparse import ArgumentParser
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import hashlib
import numpy as np
import sympy as S

HERE=Path(__file__).resolve().parent
J=SourceFileLoader("vector_source_basis",str(HERE/"check-bb-g4-ordinary-lower-finite.py")).load_module()
E,B,C,M,L,F=J.E,J.B,J.E.C,J.M,J.L,J.F
Q=S.Integer
P0=(((1,0,2,0),(0,1,0,1)),((1,1,0,0),(1,-1,2,1)))
Z=(0,)*4

def curvature_row(q,index):
    # The physical vector momentum flowing into the linear rigid vertex is -q.
    q=S.Matrix(q); gamma=M.CV.GAMMA; xi=M.CV.XI4
    row=tuple(S.expand(-sum(q[a]*((gamma[a]*gamma[b]-gamma[b]*gamma[a])*xi)[index]
                                  for a in range(4))/2) for b in range(4))
    assert q.dot(S.Matrix(row))==0
    from_vertex=np.array([complex(z) for z in row])
    from_quadratic=-2j*np.asarray(q,dtype=complex).ravel()@C.A.U.jrigid(index).terms[0].tensor
    assert np.array_equal(from_vertex,from_quadratic)
    return row

class Local(E.Bulk):
    def __init__(self,mom,pol,ext):
        super().__init__(mom,pol,ext,0,False)
        self.E=J.H.TaylorAtPoint(mom)
        self.pole=self.hatfin=0j
    def evaluate(self,terms,legs,lines,assign,ext,res):
        ck=self.colour(terms,lines,assign,ext)
        if ck is None:return
        key=ck[1]
        w=C.weights(key,self.n)[0]
        if not w:return
        project=self.projected(terms,assign)
        ee=[("Xd" if f=="Vd" else f,j,c) for f,j,c in ext]
        parts=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,project,legs,lines,assign,ee,parts)
        for power,vals in parts.get(key,{}).items():
            assert power in (self.E.zero_e,self.E.degree_one)
            self.pole+=w*self.projected_value(vals.get(0,0),ext)
            self.hatfin-=2*w*self.projected_value(vals.get(1,0),ext)
        self.sites+=1

def packet(mom,spin,slot):
    row=curvature_row(mom[1],slot)
    pol=np.array((np.eye(4,dtype=int)[spin],row),complex)
    raw=defaultdict(lambda:defaultdict(lambda:Q(0)))
    p0=h=Q(0)
    entries=[]
    for fam,src,seq,ext in C.W.census():
        if fam!="vector-antifield":continue
        b=E.Bulk(mom,pol,ext,0,False)
        b.run(E.T.select(src),tuple(map(E.T.select,seq)),ext,order=2)
        cl=Local(mom,pol,ext)
        cl.run(src,seq,ext,order=2)
        p0+=L.num(cl.pole); h+=L.num(cl.hatfin)
        for rt,num in b.rows.items():
            for k,v in num.items():
                raw[rt][k]+=L.num(v)
        if b.sites or cl.sites:
            entries.append({"cyclic_order":[v.name for v in seq],"barred":b.sites,"local":cl.sites})
    reduced=[]
    totalp=totalf=Q(0)
    for rt,num in sorted(raw.items()):
        data=[(k,str(v)) for k,v in sorted(num.items()) if v]
        if not data:continue
        q=[z for z in set(rt) if rt.count(z)>1]
        assert len(q)==1 and rt.count(q[0])==2
        constant=S.expand(sum(S.sympify(v)*S.prod((-r)**e for r,e in zip(q[0],k)) for k,v in data))
        assert constant==0
        pole,v=F.reduce(rt,[(k,S.expand(S.sympify(z))) for k,z in data])
        totalp+=pole
        totalf+=v
        reduced.append({"route":rt,"numerator":data,"pole":str(pole),"barred_finite":str(v)})
    totalp,totalf=map(S.expand,(totalp,totalf))
    assert totalp==p0==totalf.coeff(F.LOG),(totalp,p0,row)
    return {"momenta":mom.tolist(),"spin":spin,"curvature_spin":slot,"bare_curvature_row":list(map(str,row)),
            "attachment_counts":entries,"routes":reduced,
            "pole":str(totalp),"barred_finite":str(totalf),"explicit_hat_finite":str(h)}

if __name__=="__main__":
    a=ArgumentParser(); a.add_argument("--all-spins",action="store_true"); opt=a.parse_args()
    out=[packet(np.array(m),s,j) for m in P0 for s in (range(4) if opt.all_spins else (2,3)) for j in range(2)]
    for x in out:print(x["momenta"],x["spin"],x["curvature_spin"],x["pole"],x["explicit_hat_finite"],x["barred_finite"],flush=True)
    raw=(json.dumps(out,indent=1)+"\n").encode()
    (HERE/"out/bb-g2-ordinary-vector-antifield-curvature-sewing.json").write_bytes(raw)
    for r in out:
        for part in r["routes"]:
            part["numerator_monomial_count"]=len(part.pop("numerator"))
    compact={"raw_sha256":hashlib.sha256(raw).hexdigest(),"projections":out}
    (HERE/"out/bb-g2-ordinary-vector-antifield-curvature-summary.json").write_text(json.dumps(compact,indent=1)+"\n")
