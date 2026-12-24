#!/usr/bin/env python3
"""Replay the full marked g^3 tensor with a minus antifield, gluino, and vector."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json,runpy,sys
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
U=SourceFileLoader("minus_ward_attachments",str(H/"check-bb-g3-ordinary-minus-antifield-upper.py")).load_module()
args=sys.argv
try:
    sys.argv=[args[0],str(H.parents[1]/"stage25")]
    E=runpy.run_path(str(H/"replay-bmhv-xi2-minus-antifield.py"))
finally:
    sys.argv=args
B,C,M=U.B,U.C,U.M
R=E["ParamRing"]

def entries(ring):
    return {(label,w,k,n,i):E["rational"](z)
            for label,colours in ring.store.items() for w,mom in colours.items()
            for k,nh in mom.items() for n,T in nh.items()
            for i,z in np.ndenumerate(T) if abs(z)>1e-11}

def obtain():
    ext=[(f,j,"CDE"[j]) for j,f in enumerate(("L","D","V"))]
    out={}
    for mark in ("operator","bulk"):
        groups=defaultdict(lambda:{"n":0,"finite":S.zeros(4),"cycles":defaultdict(int)})
        for key,src,seq in U.assignments(ext,(("D",1),),3,mark=mark):
            s=groups[str(key)]
            prm=R(M.Model,E["Parameters"](3,0))
            uv=R(M.Model,B.Engine(3,0))
            def check(*args):
                prm.store={};uv.store={}
                R.evaluate(prm,*args)
                E["attach"](uv,*args)
                data=entries(prm)
                assert data==entries(uv)
                label=tuple(t.name for t in args[0])
                s["n"]+=1
                if data:s["cycles"][label]+=1
                for (_,key,exp,n,i),z in data.items():
                    assert exp==(0,)*12,(key,n,exp,z)
                    if n>1:continue
                    assert n==1,(key,n,exp,z)
                    w=C.weights(key,3)[0]
                    s["finite"][i]+=-2*w*z
            prm.evaluate=check
            prm.run(src,seq,ext,order=3)
        out[mark]=groups
    return out

def main():
    out=obtain()
    literal=sum((v["finite"] for groups in out.values() for v in groups.values()),S.zeros(4))/4
    # Spin coordinates, not a relation which was used to integrate the diagrams.
    sigma=M.CV.SIG
    ep=M.CV.EPS_UP
    ref=S.zeros(4)
    for s in (2,3):
        for j in range(4):
            ref[s,j]=S.expand(-5*S.I/4*sum(sigma[j][0,k]*ep[k,s-2] for k in range(2)))
    assert literal==ref,(literal,ref)
    receipt={"both_integrations_agree_per_attachment":True,
             "momentum_independent_local_tensor":True,"exterior_gluino_rows_vector_columns":list(map(str,literal)),
             "groups":{mark:{key:{"attachments":a["n"],"tensor":list(map(str,a["finite"])),
                                   "nonzero_residue_counts":[[k,v] for k,v in sorted(a["cycles"].items())]}
                             for key,a in rows.items()} for mark,rows in out.items()}}
    print(json.dumps({k:{a:(b["n"],str(b["finite"])) for a,b in v.items()} for k,v in out.items()},indent=1),flush=True)
    print("literal",literal,flush=True)
    (H/"out/bb-g3-marked-minus-antifield-tensor.json").write_text(json.dumps(receipt,indent=1)+"\n")
if __name__=="__main__":
    main()
