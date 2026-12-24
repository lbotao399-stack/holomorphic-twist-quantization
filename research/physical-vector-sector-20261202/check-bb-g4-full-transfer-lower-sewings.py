#!/usr/bin/env python3
"""Compute all nonzero lower-source sewings that can carry full-transfer boxes."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import numpy as np
import sympy as S
d=Path(__file__).resolve().parent
K=SourceFileLoader("g3_cut",str(d/"check-bb-g3-ordinary-box-cut.py")).load_module()
X=SourceFileLoader("g3_lower",str(d/"check-bb-g3-ordinary-lower-source.py")).load_module()
U=SourceFileLoader("upper_box_keys",str(d/"check-bb-g4-upper-only-boxes.py")).load_module()
P=np.array(U.P)
V=np.array(((0,0,1,0),(1,1,0,1),(0,1,1,-1),(1,0,1,1)))
C=U.PROBE
Z=S.Integer(0)

def cuts(family,mom,pol,phase):
    out=defaultdict(lambda:Z)
    if not phase:return out
    for fam,src,seq,ext in K.C.census(3):
        if fam!=family:continue
        r=K.CutRing(ext,mom,pol,1)
        r.run(src,seq,ext,order=3)
        for rt,p in r.rows.items():
            rr=tuple(sorted(tuple(map(int,x)) for x in np.array(rt)@mom))
            assert len(set(rr))==4
            key=U.F.scalar_symbol(tuple(dict.fromkeys(rr)))
            terms=tuple((k,str(K.L.num(v))) for k,v in sorted(p.items()) if v)
            if terms:out[str(key)]+=phase*K.cut(rr,terms)
    return {z:S.expand(v) for z,v in out.items() if v}

def group(i,j):
    out=defaultdict(lambda:Z)
    if C[i]==C[j]:return out
    d0=next(k for k in (1,2,3) if k not in (C[i],C[j]))
    F=K.C.structure
    if i==0:
        k,l=[x for x in range(4) if x not in (i,j)]
        mom=np.array((P[0]+P[j],P[k],P[l]))
        loop=F(d0,C[k],C[l]) # actual exterior order relative to SU(2) probe (1,2,3).
        factor=loop*F(d0,C[j],C[0])
        ec=np.einsum("m,mab->ab",V[j],np.array([K.M.C4@G for G in K.M.GAM]))@V[0]
        for fam,a in (("source-minus",1),("bulk-plus",0),("bulk-minus",1)):
            phase=factor*K.L.num(ec[a])
            for z,v in cuts(fam,mom,(V[k],V[l]),phase).items():out[z]+=v
    else:
        k=next(x for x in (1,2,3) if x not in (i,j))
        mom=np.array((P[0],P[i]+P[j],P[k]))
        factor=F(C[0],d0,C[k])*F(d0,C[i],C[j])
        vg=np.zeros(4,complex)
        for a in (0,1):
            vg[a]=-2*V[i]@K.A.U.jrigid(a).terms[0].tensor@V[j]
        ve=X.vector_gradient((-P[i]-P[j],P[i],P[j]),(V[i],V[j]))
        for fam,v in (("gluino-pair",vg),("vector-antifield",ve)):
            for z,c in cuts(fam,mom,(V[0],v,V[k]),S.Integer(factor)).items():out[z]+=c
    return {z:S.expand(v) for z,v in out.items() if v}

def main():
    keys,excluded=U.classes()
    temp={}
    for r in sorted(set(keys.values())):
        result=group(*r)
        allowed={z for z,k in keys.items() if k==r}
        assert set(result)<=allowed,(r,set(result)-allowed)
        temp.update(result)
        print(r,{z:str(x) for z,x in result.items()},flush=True)
    ref=json.loads((d/"out/bb-g4-upper-full-transfer-targets.json").read_text())
    expect=ref["lower_source_cancellation_targets"]
    assert set(temp)<=expect.keys()
    diff={z:str(S.expand(temp.get(z,Z)-S.sympify(v))) for z,v in expect.items()}
    res={"lower_coefficients":{z:str(temp.get(z,Z)) for z in expect},"residual_after_lower":diff,
         "all_twelve_cancel":set(diff.values())=={"0"}}
    (d/"out/bb-g4-full-transfer-lower-sewings.json").write_text(json.dumps(res,indent=1)+"\n")
    print("Residual after lower-source sewing:",diff,flush=True)
    assert res["all_twelve_cancel"],diff

if __name__=="__main__":main()
