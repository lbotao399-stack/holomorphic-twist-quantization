#!/usr/bin/env python3
"""Direct source 1PI Ward partners with an exterior minus gaugino antifield."""
from collections import Counter, defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
Q=SourceFileLoader("symbolic_two_field",str(H/"check-bb-g2-ordinary-auxiliary-vector-numerator-identity.py")).load_module()
B,C,L,M=Q.B,Q.C,Q.L,Q.M
F=Q.V.F
x,e=Q.x,Q.e
J=C.A.U.jrigid
B.PARITY["S"]=0; B.HAS_AXIS["S"]=False
p,q=e[:4],e[4:]
euler=S.I*sum((p[j]*M.CV.C4*g for j,g in enumerate(M.CV.GAMMA)),S.zeros(4))
vvar=M.QV_bar_spinor()
curv=[S.expand(-sum(q[a]*((Q.gamma[a]*Q.gamma[b]-Q.gamma[b]*Q.gamma[a])*Q.xi)[1]
                             for a in range(4))/2) for b in range(4)]
assert S.expand(sum(a*b for a,b in zip(curv,q)))==0
assert Q.xi[1]==0

def source(tag):
    minus=B.Term([B.Slot(tag,"r")],np.array(2*M.KS),colour=[("d","r","B")],name="source_minus_antifield")
    return C.A.contract_source(M.product(M.f_part("A"),[minus],"curvature_times_antifield"))

def tagged(j):
    t=J(j).terms[0]
    return B.Vertex("varied_rigid_curvature_antifield",[
        B.Term([B.Slot("S",t.slots[0].col),*t.slots[1:]],t.tensor,colour=t.colour,name=t.name,order=t.order)],1)

def packets():
    for name,src,seq,ext in C.W.census():
        if name=="vector-antifield":
            yield "varied_vector_antifield",src,seq,ext,lambda v,s:sum(L.num(v[s,j])*curv[j] for j in range(4))
        if name in ("source-minus","bulk-minus"):
            yield "varied_vector_"+name,src,seq,[("D",1,"D"),("V",0,"C")],lambda v,s:sum(L.num(v[j])*L.num(vvar[j,s]) for j in range(4))
    ff=C.A.contract_source(M.product(M.f_part("A"),M.f_part("B"),"curvature_squared"))
    ext=[("D",1,"D"),("S",0,"C")]
    a=J(1)
    for j in (0,1):
        b=tagged(j)
        for seq in ((a,b),(b,a)):
            yield f"varied_bulk_antifield_{j}",ff,seq,ext,lambda v,s,j=j:L.num(v)*euler[j,s]
        yield f"original_spectator_{j}",source("D"),(b,),ext,lambda v,s,j=j:L.num(v)*euler[j,s]
    yield "original_varied",source("S"),(a,),ext,lambda v,s:L.num(v)*euler[1,s]

def compute(local):
    out=defaultdict(lambda:defaultdict(lambda:[S.Integer(0)]*4))
    cnt=Counter()
    for name,src,seq,ext,transform in packets():
        d=Q.Symbolic(ext,local)
        d.run(src if local else Q.A.T.select(src),seq if local else tuple(map(Q.A.T.select,seq)),ext,order=2)
        cnt[name]+=d.count
        for rt,pol in d.values.items():
            for (k,ex),v in pol.items():
                if not np.any(v):continue
                mon=S.prod(t**j for t,j in zip(e if local else x+e,ex if local else k+ex))
                for s in range(4):
                    out[name][(rt,k) if local else rt][s]+=mon*transform(v,s)
    return {k:{route:z for route,v in rs.items() if any(z:=list(map(S.expand,v)))}
            for k,rs in out.items()},dict(cnt)

def accounting(raw,local,pq,spin):
    sub=dict(zip(e,sum(pq,())))
    groups={}
    for name,rs in raw.items():
        dp=finite=S.Integer(0)
        for rt,vs in rs.items():
            route=tuple(sorted(tuple(a*u+b*v for u,v in zip(*pq)) for a,b in rt))
            pol=S.Poly(vs[spin].subs(sub),*x)
            if not pol.is_zero:
                pp,ff=F.reduce(route,pol.terms())
                dp+=pp;finite+=ff
        lp=sum(vs[spin].subs(sub) for (_,n),vs in local.get(name,{}).items() if n==0)
        hat=-2*sum(vs[spin].subs(sub) for (_,n),vs in local.get(name,{}).items() if n==1)
        assert S.expand(dp-lp)==0,(name,pq,spin,dp,lp)
        groups[name]=list(map(S.expand,(dp,finite,hat)))
    return groups

def main():
    raw,bc=compute(False); local,lc=compute(True)
    print("barred",bc, "local",lc,flush=True)
    print({k:{} if not v else {str(rt): [len(S.Poly(z,*Q.variables).terms()) if z else 0 for z in zs] for rt,zs in v.items()} for k,v in raw.items()},flush=True)
    print("local results",local,flush=True)
    cases=[]
    for pq in Q.V.P0:
        for s in (2,3):
            a=accounting(raw,local,pq,s)
            tot=[S.expand(sum(z[i] for z in a.values())) for i in range(3)]
            print(pq,s, {k:list(map(str,r)) for k,r in a.items()}, "totals",tot,flush=True)
            cases.append({"momenta":pq,"spin":s,"packets":{k:list(map(str,r)) for k,r in a.items()},
                          "sum_pole_barred_finite_hat":list(map(str,tot))})
    (H/"out/bb-g2-ordinary-minus-antifield-ward.json").write_text(json.dumps(
        {"barred_attachments":bc,"local_attachments":lc,"projections":cases},indent=1)+"\n")

if __name__=="__main__":
    main()
