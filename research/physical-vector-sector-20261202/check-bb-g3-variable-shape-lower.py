#!/usr/bin/env python3
"""Direct ordinary lower Ward source on the variable BMHV g^3 shape."""
from collections import defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import combinations
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
M=SourceFileLoader("moving_bulk",str(H/"check-bb-g3-variable-shape-moving-bulk.py")).load_module()
U,B,F,z,p,q,r=M.U,M.B,M.F,M.z,M.p,M.q,M.r
log_labels={x:S.Symbol("log_"+name) for x,name in [
    (S.Integer(2),"2"),(S.Integer(5),"5"),(z*z+2*z+15,"pr2"),
    (z*z+10,"qr2"),(z*z+2*z+19,"pqr2")]}
triangles={frozenset((S.Integer(5),z*z+10,z*z+2*z+19)):S.Symbol("triangle_p_qr"),
           frozenset((S.Integer(2),z*z+2*z+15,z*z+2*z+19)):S.Symbol("triangle_pr_q")}
LOG=F.LOG
basis=(LOG,*log_labels.values(),*triangles.values())

class Ring(B.Ring):
    def __init__(self,local,pol,sign):
        super().__init__(U.M.Model,M.Engine(local))
        self.local,self.pol,self.sign=local,pol,sign
        self.rows=defaultdict(lambda:defaultdict(complex))
    def evaluate(self,terms,legs,lines,assign,ext,results):
        key=self.colour(terms,lines,assign,ext)
        if key is None:return
        w=U.C.weights(key[1],2)[0]*self.sign
        if not w:return
        raw=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,terms,legs,lines,assign,ext,raw)
        rt=np.zeros((len(terms),3),dtype=int)
        for (i,_),j in assign.items():
            if i:rt[i:,ext[j][1]]+=1
        route=tuple(sorted((tuple(S.expand(b) for b in a) for a in (S.Matrix(rt)*M.pt).tolist()),
                           key=lambda w:tuple(S.default_sort_key(x) for x in w)))
        for idx,h in raw.get(key[1],{}).items():
            if self.local:
                assert idx in (self.E.zero_e,self.E.c0,self.E.c1)
                cand=[(n,int(idx==self.E.c1),a) for n,a in h.items() if n in (0,1)]
            else:
                m,k,e=idx
                assert m==len(route) and not any(e[1:])
                cand=[(k,e[0],h[0])] if 0 in h else []
            for k,d,a in cand:
                for p in self.pol:a=np.tensordot(a,p,axes=(0,0))
                if a:self.rows[route][k,d]+=a*w

@lru_cache(None)
def scalar(routes,powers):
    n=len(routes)
    if n==2:
        x=S.expand(F.sq(*routes))
        t=log_labels[x]
        if powers==(1,1):return 1,2+LOG-t
        assert sorted(powers)==[1,2],powers
        return -1/x,(-LOG+t)/x
    assert n==3
    loc=frozenset(S.expand(F.sq(a,b)) for a,b in combinations(routes,2))
    if powers==(1,1,1):return 0,triangles[loc]
    assert sorted(powers)==[1,1,2],powers
    inv=S.Matrix(n,n,lambda a,b:S.expand(F.sq(routes[a],routes[b]))).inv()
    i=powers.index(2)
    po=fi=S.S.Zero
    for j in range(n):
        x=S.expand(F.sq(*[routes[k] for k in range(n) if j!=k]))
        a=S.cancel(-2*inv[i,j]/x)
        po+=a
        fi+=a*(LOG-log_labels[x])
    return po,fi

def normal(x):
    poly=S.Poly(S.expand(x),*basis)
    return sum(S.cancel(c)*S.prod(t**v for t,v in zip(basis,e)) for e,c in poly.terms())

def produce():
    F.scalar=scalar
    F.setup=M.setup
    Angular=SourceFileLoader("shape_angular",str(H/"bmhv-variable-shape-angular.py")).load_module()
    Angular.install(F,z)
    U.geometry=lambda _:((tuple(p),tuple(q),tuple(r.subs(z,0))),(0,1,0,0))
    rows={}
    physical=(S.Matrix.vstack(p.T,(q+r).T,S.zeros(1,4)),
              S.Matrix.vstack((p+r).T,q.T,S.zeros(1,4)))
    for name,ext,_,pol,tags,sign in U.lower(2):
        mt=physical[0 if name=="vary_vector_antifield_nonlinear" else 1]
        M.pt=mt
        M.pt0=np.array(mt.subs(z,0)).astype(int)
        M.pt1=np.array(mt.diff(z)).astype(int)
        sums=defaultdict(lambda:defaultdict(complex))
        uv=defaultdict(complex)
        for key,src,seq in U.assignments(ext,tags,2,len(tags)==2):
            a=M.barred(src);b=tuple(map(M.barred,seq))
            if a.terms and all(v.terms for v in b):
                raw=Ring(False,pol,sign)
                raw.run(a,b,ext,order=2)
                for rt,data in raw.rows.items():
                    for k,v in data.items():sums[rt][k]+=v
            local=Ring(True,pol,sign)
            local.run(src,seq,ext,order=2)
            for data in local.rows.values():
                for k,v in data.items():uv[k]+=v
        po=fi=S.S.Zero
        for rt,data in sums.items():
            c=defaultdict(lambda:S.S.Zero)
            for (k,d),a in data.items():
                if a:c[k]+=U.L.num(a)*z**d
            if not c or len(set(rt))<2:continue
            pion,fin=F.reduce(rt,list(c.items()))
            po+=pion;fi+=fin
        loc=[S.expand(sum(U.L.num(v)*z**d for (h,d),v in uv.items() if h==j)) for j in (0,1)]
        assert S.cancel(po-loc[0])==0,(name,po,loc)
        row=[S.cancel(po),normal(fi),-2*loc[1]]
        rows[name]=row
        print(name,row,flush=True)
    return rows

def at_point(row,value):
    subs={t:S.log(x.subs(z,value)) for x,t in log_labels.items()}
    subs.update({t:S.Symbol("triangle_"+"_".join(map(str,sorted(x.subs(z,value) for x in k))))
                 for k,t in triangles.items()})
    return [S.expand(x.subs(z,value).xreplace(subs)) for x in row]

def main():
    res=produce()
    rec=json.loads((H/"out/bb-g3-ordinary-minus-antifield-polarization-basis-geometry0.json").read_text())
    old=next(x for x in rec["rows"] if x["gluino_spin"]==2 and x["vector_unit_component"]==1)
    for name,row in res.items():
        prior=list(map(S.sympify,old["full_groups"]["lower/"+name]))
        assert all(S.simplify(a-b)==0 for a,b in zip(at_point(row,2),prior)),name
    U.geometry=lambda _:((tuple(p),tuple(q),tuple(r.subs(z,-1))),(0,1,0,0))
    for name,ext,m,pol,tags,sgn in U.lower(2):
        raw,_=U.all_amplitudes(ext,np.array(m,dtype=int),pol,tags,2,sgn)
        assert all(S.simplify(a-b)==0 for a,b in zip(at_point(res[name],-1),raw)),name
    I=S.I
    assert res["vary_plus_antifield_nonlinear"]==[0,0,0]
    a,b,c=res["vary_minus_antifield_nonlinear"]
    assert a==16*I and c==0
    assert S.expand(b-8*I*(2*LOG+4-log_labels[S.Integer(2)]-log_labels[z*z+2*z+15]))==0
    total=[normal(sum(row[j] for row in res.values())) for j in range(3)]
    out={"groups":{k:list(map(str,v)) for k,v in res.items()},"total":list(map(str,total)),
         "polarization":"gluino_dot1 / minus antifield / Cartesian V1",
         "points_checked_per_group":[2,-1],"independent_symbolic_taylor_poles_agree":True}
    (H/"out/bb-g3-variable-shape-lower.json").write_text(json.dumps(out,indent=2)+"\n")
    print("SUM",total)

if __name__=="__main__":
    main()
