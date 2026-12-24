#!/usr/bin/env python3
"""The pure bulk bracket at the second noncommuting open-color probe."""
from pathlib import Path
from importlib.machinery import SourceFileLoader
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/f"{n}.py")).load_module()
B=load("replay-open-derivative-g3-ordinary-bulk")
P=load("replay-open-derivative-g3-second-probe")
M,L,K=B.M,B.L,B.K

def main():
    colors,mom,pol=P.PROBES["second"]
    A,J,Pc,Q,R=colors
    p,q,r=map(np.array,mom)
    lam,v,w=map(np.array,pol)
    z=p+r
    fp=M.f_part()[0].tensor@z
    comp=tuple(B.tree(False,(z,q),(b,v),(J,Q),("V","V"),0,(A,J))["partial"] for b in np.eye(4))
    j=next(j for j in range(4) if fp[j])
    sr=S.expand(comp[j]/L.num(fp[j]))
    assert all(a==S.expand(sr*L.num(b)) for a,b in zip(comp,fp))
    se=B.tree(True,(z,q),(1,v),(J,Q),("D","V"),0,(A,J))["partial"]
    for i in (A,J):
        assert all(not B.tree(False,(p+q,r),(b,w),(i,R),("V","V"),0,(A,J))["partial"] for b in np.eye(4))
        assert not B.tree(True,(p+q,r),(1,w),(i,R),("D","V"),0,(A,J))["partial"]
    sig=np.asarray([M.C4@x for x in M.GAM])
    kin=(1j*np.einsum("m,mab->ab",p,sig)@lam)[1]
    Vr=M.QV_bar_spinor()@lam
    tree_V=B.tree(False,(p,q,r),(Vr,v,w),(Pc,Q,R),("V","V","V"),1,(A,J))
    tree_D=B.tree(True,(p,q,r),(kin,v,w),(Pc,Q,R),("D","V","V"),1,(A,J))
    x,y=sum(tree_V.values()),sum(tree_D.values())
    eps=B.N.C.OUT.O.eps
    color=eps((J,Pc,R))
    assert color==-1
    vals={}
    groups={}
    for (kind,fam),(coeff,records) in B.raw_bulk(np.array((-z,p,r)),lam,w).items():
        key=kind+" "+fam
        vals[key]=list(map(S.expand,(tx*color*(se if kind=="Euler" else -sr) for tx in coeff)))
        groups[key]=records
    ls=K.LOG-S.log(int(p@p))
    vals["two-point"]=[2*(x+y),S.expand(2*(x*(2+ls)+y*(1+ls))),S.S.Zero]
    s=[S.expand(sum(v[i] for v in vals.values())) for i in range(3)]
    assert s[1].coeff(K.LOG)==s[0]
    print("tree V",tree_V,"tree lambda antifield",tree_D,"two sewings",se,sr)
    print("bulk subtotal",*s,flush=True)
    data=dict(tree_V={k:str(v) for k,v in tree_V.items()},tree_D={k:str(v) for k,v in tree_D.items()},
              sew=[str(se),str(sr)],families={k:list(map(str,v)) for k,v in vals.items()},
              subtotal=list(map(str,s)),groups=groups)
    (H/"out/open-relative-g3-second-probe-bulk.json").write_text(json.dumps(data,indent=2)+"\n")
if __name__=="__main__":main()
