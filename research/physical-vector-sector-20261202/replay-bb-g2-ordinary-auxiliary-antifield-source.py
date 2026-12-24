#!/usr/bin/env python3
"""Direct BMHV source-partner triangle with one auxiliary antifield."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
G=SourceFileLoader("source_aux_gluino_pair",str(H/"check-bb-g4-ordinary-gluino-pair.py")).load_module()
T,C,B,L,M,F=G.T,G.C,G.B,G.L,G.M,G.F
B.HAS_AXIS["Da"]=False
B.PARITY["Da"]=1
x=M.XI@M.C4
rigid=B.Vertex("auxiliary_rigid_interaction",[
    B.Term([B.Slot("V","y"),B.Slot("L","z"),B.Slot("Da","a")],
           -M.g*np.array([x@M.G5@g for g in M.GAM]),
           bilinears=[("c",1,[])],colour=[("a","y","z")],
           name="auxiliary_bar_V_lambda"),
    B.Term([B.Slot("V","y",hat=True,label="m"),B.Slot("L","z"),B.Slot("Da","a")],
           -M.g*x,bilinears=[("c",1,["m"])],colour=[("a","y","z")],
           name="auxiliary_hat_V_lambda")],1)

source=C.A.contract_source(M.product(M.f_part("A"),M.f_part("B"),"curvature_squared"))
source=B.Vertex(source.name,[t for t in source.terms if len(t.slots)==2],0)
gg=M.gaugino_gluon()
ext=[("L",0,"C"),("Da",1,"D")]

def integrals(mom,spin):
    pol=np.array((np.eye(4,dtype=int)[spin],np.zeros(4,dtype=int)))
    w=[]
    for seq in ((gg,rigid),(rigid,gg)):
        loops=G.Two(mom,pol,ext,0,False)
        loops.run(T.select(source),tuple(map(T.select,seq)),ext,order=2)
        hats=G.Two(mom,pol,ext,0,True)
        hats.run(source,seq,ext,order=2)
        raw=G.exact_raw(loops.rows)
        p=f=S.Integer(0)
        for rt,row in raw:
            assert len(rt)==len(set(rt))==3
            a,b=F.reduce(rt,[(k,S.expand(S.sympify(z))) for k,z in row])
            p+=a; f+=b
        p,f=map(S.expand,(p,f))
        hp,hf=map(L.num,(hats.pole,hats.hatfin))
        assert p==hp==f.coeff(F.LOG),(p,hp)
        w.append({"cyclic_order":[j.name for j in seq],"wick_attachments":loops.sites,
                  "local_attachments":hats.sites,"pole":str(p),"barred_finite":str(f),
                  "explicit_hat_finite":str(hf),"routes":raw})
    value=S.expand(sum(S.sympify(z["barred_finite"])+S.sympify(z["explicit_hat_finite"]) for z in w))
    print(mom.tolist(),spin,value,flush=True)
    return {"momenta":mom.tolist(),"spin_component":spin,"ordinary_primitive_finite":str(value),"packets":w}

if __name__=="__main__":
    cases=[((1,0,2,0),(0,1,0,1)),((1,1,0,0),(1,-1,2,1))]
    result=[integrals(np.array(p),s) for p in cases for s in range(4)]
    (H/"out/bb-g2-ordinary-auxiliary-antifield-source.json").write_text(json.dumps(result,indent=1)+"\n")
