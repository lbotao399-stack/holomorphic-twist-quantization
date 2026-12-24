#!/usr/bin/env python3
"""Direct variable-shape cubic BMHV bulk loop with the minus antifield as spectator."""
from collections import defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import combinations
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name,str(H/(name+".py"))).load_module()
P=load("check-bb-g3-ordinary-minus-antifield-bulk")
F=load("bmhv-routed-finite-masters")
U,B=P.U,P.U.B
z=S.Symbol("z",real=True)
p,q,r=map(S.Matrix,[(1,0,2,0),(0,1,0,1),(z,-1,1,2)])
pt=S.Matrix.vstack((-p-r).T,p.T,r.T)
pt0=np.array(pt.subs(z,0)).astype(int)
pt1=np.array(pt.diff(z)).astype(int)
T=S.Symbol("triangle_pr")
R,W=z*z+6,z*z+2*z+15
logs={S.Integer(5):S.log(5),R:S.Symbol("log_r2"),W:S.Symbol("log_pr2")}
l=np.eye(4,dtype=int)[2]
v=np.eye(4,dtype=int)[1]

class Engine(B.Engine):
    def __init__(self,local):
        super().__init__(3,1 if local else 12)
        self.local=local
        self.c0=(1,)+(0,)*11 if local else self.zero_e
        self.c1=(0,1)+(0,)*10 if local else (1,)+(0,)*11
    def momvec(self,mom,axis):
        k,cs=mom
        t=super().momvec((k,[0]*3),axis)
        for E,pt in ((self.c0,pt0),(self.c1,pt1)):
            got=np.asarray(cs)@pt
            if np.any(got):t.t[(0,self.zero_k,E)]=got
        return t
    def inv_sq(self,mom):
        a={(1,self.zero_k,self.zero_e):np.array(1.)}
        if self.local:
            k,c=mom
            for E,pt in ((self.c0,pt0),(self.c1,pt1)):
                for mu,x in enumerate(np.asarray(c)@pt):
                    if x:a[2,tuple(int(i==mu) for i in range(4)),E]=np.array(-2*k*x)
        return B.PT([],a)
    def uv(self,X,h):
        if self.local:return super().uv(X,h)
        if h:return {}
        return X.t

class Raw(B.Ring):
    def __init__(self,local,pol):
        super().__init__(U.M.Model,Engine(local))
        self.pol=pol
        self.rows=defaultdict(lambda:defaultdict(complex))
        self.local=local
    def evaluate(self,terms,legs,lines,assign,ext,results):
        ck=self.colour(terms,lines,assign,ext)
        if ck is None:return
        w=U.C.weights(ck[1],3)[0]
        if not w:return
        data=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,terms,legs,lines,assign,ext,data)
        rr=np.zeros((len(terms),3),dtype=int)
        for (m,_),j in assign.items():
            if m:rr[m:,ext[j][1]]+=1
        # Identify equal actual routes before reduction, including the
        # first and last route if all three loop momenta enter away
        # from the anchor. The bulk momenta sum to zero.
        route=tuple(sorted((tuple(a) for a in (S.Matrix(rr)*pt).tolist()),
                           key=lambda w:tuple(S.default_sort_key(x) for x in w)))
        for ix,hh in data.get(ck[1],{}).items():
            if self.local:
                assert ix in (self.E.zero_e,self.E.c0,self.E.c1)
                tags=[(n,ix==self.E.c1,a) for n,a in hh.items() if n in (0,1)]
            else:
                n,ks,es=ix
                assert n==len(route) and not any(es[1:])
                tags=[(ks,es[0],hh[0])] if 0 in hh else []
            for first,de,A in tags:
                for d,slot in self.pol:
                    a=A
                    for rhs in (slot,l,v):a=np.tensordot(a,rhs,axes=(0,0))
                    if a:self.rows[route][first,de+d]+=a*w


@lru_cache(None)
def scalar(routes,powers):
    n=len(routes)
    if n==2:
        x=S.expand(F.sq(*routes))
        log=logs[x]
        if powers==(1,1):return 1,2+F.LOG-log
        assert sorted(powers)==[1,2]
        return -1/x,(-F.LOG+log)/x
    assert n==3
    assert {S.expand(F.sq(a,b)) for a,b in combinations(routes,2)}==set(logs)
    if powers==(1,1,1):return 0,T
    assert sorted(powers)==[1,1,2],powers
    inv=S.Matrix(n,n,lambda a,b:S.expand(F.sq(routes[a],routes[b]))).inv()
    i=powers.index(2)
    P=V=S.S.Zero
    for j in range(3):
        x=S.expand(F.sq(*[routes[k] for k in range(3) if j!=k]))
        a=S.cancel(-2*inv[i,j]/x)
        P+=a
        V+=a*(F.LOG-logs[x])
    return P,V

@lru_cache(None)
def setup(routes):
    n=len(routes)
    ds=S.symbols("D:"+str(n))
    origin=S.Matrix(routes[0])
    diffs=[S.Matrix(v)-origin for v in routes[1:]]
    Q=S.Matrix.hstack(*diffs)
    G=(Q.T*Q).applyfunc(S.expand)
    inv=G.inv().applyfunc(S.cancel)
    T=(S.eye(4)-Q*inv*Q.T).applyfunc(S.cancel)
    mu=(Q*inv*S.Matrix([(ds[i]-ds[0]-d.dot(d))/2 for i,d in enumerate(diffs,1)])).applyfunc(S.cancel)
    return ds,origin,mu,T,S.cancel(ds[0]-mu.dot(mu))

def normal(expr):
    expr=S.expand(expr)
    basis=(T,F.LOG,*logs.values())
    # Collect the kinematic monomials in the independent integral/log
    # tags before applying rational-function normalization in z.
    parts=[]
    for tag in basis:
        c=expr.coeff(tag)
        parts.append(S.cancel(c)*tag)
        expr-=c*tag
    return S.expand(S.cancel(expr)+sum(parts))

def barred(v):
    return B.Vertex(v.name,[a for a in v.terms if not any(x.hat for x in a.slots)
                    and not a.hat_mom and all(not c[2] for c in a.bilinears)],v.order)

def produce():
    F.scalar=scalar
    F.setup=setup
    answers={}
    for kind in ("Euler","rigid"):
        aa=np.array((0,1,0,0)) if kind=="Euler" else U.M.f_part()[0].tensor@(-pt0[0])
        pol=[(0,aa)]
        if kind=="rigid":pol.append((1,U.M.f_part()[0].tensor@(-pt1[0])))
        ext=[(f,j,"CDE"[j]) for j,f in enumerate(("L" if kind=="Euler" else "Vd","L","V"))]
        for fam,variants,weight in P.B.D.configs(kind):
            plain=defaultdict(lambda:defaultdict(complex))
            local=defaultdict(complex)
            for src,seq in variants:
                order=sum(v.order for v in seq)
                A=Raw(False,pol)
                sv=barred(src);seqb=tuple(map(barred,seq))
                if sv.terms and all(v.terms for v in seqb):A.run(sv,seqb,ext,order=order)
                L=Raw(True,pol);L.run(src,seq,ext,order=order)
                for rt,data in A.rows.items():
                    for k,x in data.items():plain[rt][k]+=x
                for data in L.rows.values():
                    for k,x in data.items():local[k]+=x
            po=fi=S.S.Zero
            for rt,powers in plain.items():
                data=defaultdict(lambda:S.S.Zero)
                for (k,d),x in powers.items():
                    if x:data[k]+=U.L.num(x)*z**d
                if not data:continue
                assert 2<=len(set(rt))<=3
                p0,f0=F.reduce(rt,list(data.items()))
                po+=p0;fi+=f0
            loc=[S.expand(sum(U.L.num(x)*z**d for (h,d),x in local.items() if h==j)) for j in (0,1)]
            assert S.cancel(po-loc[0])==0,(kind,fam,po,loc)
            phase=(-2 if kind=="Euler" else 2)*U.L.num(U.M.KS)*weight
            name=kind+"_"+fam
            answers[name]=[normal(phase*po),normal(phase*fi),S.expand(-2*phase*loc[1])]
            print(name,*answers[name],flush=True)
    return answers

def at_point(row,d):
    vals={T:S.Symbol("triangle_"+"_".join(map(str,sorted(S.sympify(x).subs(z,d) for x in logs))))}
    vals.update({v:S.log(k.subs(z,d)) for k,v in logs.items()})
    return [S.simplify(a.subs(z,d).xreplace(vals)) for a in row]

def main():
    a=produce()
    receipt=json.loads((H/"out/bb-g3-ordinary-minus-antifield-polarization-basis-geometry0.json").read_text())
    row=next(x for x in receipt["rows"] if x["gluino_spin"]==2 and x["vector_unit_component"]==1)
    for name,result in a.items():
        prior=list(map(S.sympify,row["full_groups"]["bulk/"+name]))
        assert all(S.simplify(u-v)==0 for u,v in zip(at_point(result,2),prior)),name
    # Direct on an independent shape point, with the same spins.
    old=P.B.K
    assert old is not F
    for mode, rows in P.B.ordinary(np.array(pt.subs(z,-1)).astype(int),(l,v)).items():
        phase=(-2 if mode=="Euler" else 2)*U.L.num(U.M.KS)
        for name,raw in rows.items():
            assert all(S.simplify(u-phase*t)==0 for u,t in zip(at_point(a[mode+"_"+name],-1),raw)),(mode,name)
    full=[normal(sum(row[j] for row in a.values())) for j in range(3)]
    out={"groups":{k:list(map(str,v)) for k,v in a.items()},"total":list(map(str,full)),
         "points_checked_per_group":[2,-1],"independent_symbolic_taylor_poles_agree":True}
    (H/"out/bb-g3-variable-shape-moving-bulk.json").write_text(json.dumps(out,indent=2)+"\n")
    print("SUM",full)

if __name__=="__main__":
    main()
