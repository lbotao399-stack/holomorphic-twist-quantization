#!/usr/bin/env python3
"""Compute the incoming two-gaugino-antifield packets on the auxiliary probes."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import numpy as np
import sympy as S

HERE=Path(__file__).resolve().parent
V=SourceFileLoader("vector_curvature_data",str(HERE/"check-bb-g2-ordinary-vector-antifield-curvature-sewing.py")).load_module()
E,B,C,M,L,F=V.E,V.B,V.C,V.M,V.L,V.F
B.PARITY["S"]=0
B.HAS_AXIS["S"]=False
J=C.A.U.jrigid
def tagged(slot):
    t=J(slot).terms[0]
    v=B.Term([B.Slot("S",t.slots[0].col),*t.slots[1:]],t.tensor,
             colour=t.colour,name="rigid_curvature_second_antifield",order=t.order)
    return B.Vertex("rigid_curvature_second_antifield",[v],1)

def packet(mom,family,spin):
    plus=J(0)
    other=tagged(spin)
    ff=C.A.contract_source(M.product(M.f_part("A"),M.f_part("B"),"curvature_squared"))
    minus=B.Term([B.Slot("S","r")],np.array(2*M.KS),colour=[("d","r","B")],name="source_minus_antifield")
    fm=C.A.contract_source(M.product(M.f_part("A"),[minus],"curvature_times_antifield"))
    # The tags distinguish the two checked external roles even for plus-plus.
    ext=[("D",0,"C"),("S",1,"D")]
    src,seq=(ff,[(plus,other),(other,plus)]) if family=="rigid-rigid" else (fm,[(plus,)])
    rows=[]
    pole=fin=hat=S.Integer(0)
    for v in seq:
        raw=E.Bulk(mom,np.zeros((2,4)),ext,0,False)
        raw.run(E.T.select(src),tuple(map(E.T.select,v)),ext,order=2)
        local=V.Local(mom,np.zeros((2,4)),ext)
        local.run(src,v,ext,order=2)
        p=b=S.Integer(0)
        numerator=[]
        for route,n in sorted(raw.rows.items()):
            poly=[(k,L.num(z)) for k,z in sorted(n.items()) if z]
            if not poly:continue
            p0,f0=F.reduce(route,poly)
            p+=p0; b+=f0
            numerator.append({"route":route,"polynomial":[[k,str(z)] for k,z in poly]})
        h=L.num(local.hatfin)
        assert S.expand(p)==L.num(local.pole)
        assert S.expand(b).coeff(F.LOG)==p
        pole+=p; fin+=b; hat+=h
        rows.append({"ordinary_attachments":raw.sites,"local_attachments":local.sites,
                     "pole":str(p),"barred_finite":str(b),"explicit_hat_finite":str(h),"numerators":numerator})
    return {"family":family,"converted_antifield_spin":spin,"pole":str(S.expand(pole)),
            "barred_finite":str(S.expand(fin)),"explicit_hat_finite":str(S.expand(hat)),"cycles":rows}

if __name__=="__main__":
    out=[]
    for p,q in V.P0:
        mom=np.array((q,p))
        r=[packet(mom,"rigid-rigid",s) for s in (0,1)]+[packet(mom,"rigid-source-minus",1)]
        print("physical momenta",p,q,flush=True)
        for v in r:print(v["family"],v["converted_antifield_spin"],v["pole"],v["explicit_hat_finite"],v["barred_finite"],flush=True)
        coefficient=[]
        for spin in (2,3):
            ey=[L.num(1j*sum(k*(M.C4@g)[j,spin] for k,g in zip(p,M.GAM))) for j in (0,1)]
            val=S.expand(sum(ey[x["converted_antifield_spin"]]*S.sympify(x["barred_finite"]) for x in r))
            print("Euler",spin,"bare source",val,flush=True)
            coefficient.append({"gluino_spin":spin,"euler":list(map(str,ey)),"barred_finite":str(val)})
        out.append({"gluino_momentum":p,"plus_antifield_momentum":q,"ordinary":r,"euler_projected":coefficient})
    z=((1,1,0,0),(-1,0,1,0))
    control=packet(np.array(z),"rigid-rigid",1)
    tau=S.Symbol("triangle_2_2_2")
    assert S.expand(S.sympify(control["barred_finite"])+4*(1+S.I)*tau/3)==0
    (HERE/"out/bb-g2-ordinary-two-antifield-euler-sewing.json").write_text(json.dumps({
        "physical_projections":out,"equal_scale_incoming_calibration":{"momenta":z,"result":control}},indent=1)+"\n")
