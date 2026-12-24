#!/usr/bin/env python3
"""Close the projected plus-antifield ordinary composite 1PI Ward numerator."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
Q=SourceFileLoader("aux_vec_identity",str(H/"check-bb-g2-ordinary-auxiliary-vector-numerator-identity.py")).load_module()
B,C,M,L=Q.B,Q.C,Q.M,Q.L
p=Q.e[:4]
euler=S.I*sum((p[j]*M.CV.C4*g for j,g in enumerate(M.CV.GAMMA)),S.zeros(4))
vvar=M.QV_bar_spinor()

def add_case(key,pols,src,seq,ext,local,out):
    d=Q.Symbolic(ext,local)
    d.run(src if local else Q.A.T.select(src),seq if local else tuple(map(Q.A.T.select,seq)),ext,order=2)
    for rt,n in d.values.items():
        for (k,ex),v in n.items():
            if not np.any(v):continue
            mon=S.prod(t**j for t,j in zip(Q.e if local else Q.variables,ex if local else k+ex))
            for spin in range(4):
                z=(sum(L.num(v[j])*L.num(vvar[j,spin]) for j in range(4)) if pols is None else
                   L.num(v)*euler[pols,spin])
                out[key][(rt,k) if local else rt][spin]+=mon*z
    return d.count

def compute(local):
    out=defaultdict(lambda:defaultdict(lambda:[S.Integer(0)]*4))
    cnt=defaultdict(int)
    for name,src,seq,ext in C.W.census():
        if name!="bulk-plus":continue
        ext=[("D",1,"D"),("V",0,"C")]
        cnt["varied_exterior_vector"]+=add_case("varied_exterior_vector",None,src,seq,ext,local,out)
    J=C.A.U.jrigid
    plus=J(0)
    ff=C.A.contract_source(M.product(M.f_part("A"),M.f_part("B"),"curvature_squared"))
    B.PARITY["S"]=0; B.HAS_AXIS["S"]=False
    minus=B.Term([B.Slot("S","r")],np.array(2*M.KS),colour=[("d","r","B")],name="source_minus_antifield")
    fm=C.A.contract_source(M.product(M.f_part("A"),[minus],"curvature_times_antifield"))
    e=[("D",1,"D"),("S",0,"C")]
    for j in (0,1):
        t=J(j).terms[0]
        other=B.Vertex("rigid_curvature_second_antifield",[B.Term([B.Slot("S",t.slots[0].col),*t.slots[1:]],t.tensor,
                      colour=t.colour,name="rigid_curvature_second_antifield")],1)
        for seq in ((plus,other),(other,plus)):
            name=f"varied_exterior_antifield_{j}"
            cnt[name]+=add_case(name,j,ff,seq,e,local,out)
    cnt["varied_source_minus_antifield"]+=add_case("varied_source_minus_antifield",1,fm,(plus,),e,local,out)
    ans={k:{r:list(map(S.expand,z)) for r,z in v.items() if any(map(S.expand,z))} for k,v in out.items()}
    return ans,dict(cnt)

ordinary,w=compute(False)
local,h=compute(True)
assert not any(local.values()),local
aux,k=Q.get("auxiliary")
assert not ordinary.get("varied_source_minus_antifield") and not ordinary.get("varied_exterior_antifield_0")
routes=set(aux).union(*(z.keys() for z in ordinary.values()))
assert len(routes)==2 and all(len(r)==3 for r in routes)
counts=[]
zero=[0]*4
for rt in sorted(routes):
    v=ordinary["varied_exterior_vector"].get(rt,zero)
    a=ordinary["varied_exterior_antifield_1"].get(rt,zero)
    g=aux.get(rt,zero)
    assert all(S.expand(v[j]+a[j]-g[j]/2)==0 for j in range(4)),rt
    counts.append({"route":rt,"varied_exterior_vector_monomials":[len(S.Poly(z,*Q.variables).terms()) if z else 0 for z in v],
                   "varied_exterior_minus_antifield_monomials":[len(S.Poly(z,*Q.variables).terms()) if z else 0 for z in a]})
report={"unrestricted_cartesian_momenta":True,"source_transfer_not_set_to_zero":True,
        "projection":"one physical gluino, one exterior plus gaugino antifield; two rigid factors",
        "order_in_g":2,"ordinary_source_1pi_ward_numerators_zero":True,
        "pole_and_explicit_evanescent_finite_zero":True,
        "barred_attachments":w,"local_attachments":h,"routes":counts}
(H/"out/bb-g2-ordinary-plus-antifield-ward-symbolic.json").write_text(json.dumps(report,indent=1)+"\n")
print(json.dumps(report,indent=1))
