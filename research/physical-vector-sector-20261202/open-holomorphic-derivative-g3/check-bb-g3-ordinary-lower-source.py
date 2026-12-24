#!/usr/bin/env python3
"""Nonlinear classical sewing into exact two-field ordinary bb source insertions."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import permutations,product
from math import prod
from pathlib import Path
import argparse,json
import numpy as np
import sympy as S
root=Path(__file__).resolve().parent
P0=SourceFileLoader("bb_g3_inputs",str(root/"bb-g3-probe-data.py")).load_module()
W=SourceFileLoader("ordinary_g2",str(root/"check-bb-g2-ordinary-two-field-ward.py")).load_module()
F=SourceFileLoader("finite_masters",str(root/"bmhv-routed-finite-masters.py")).load_module()
A,B,L,M=W.A,W.B,W.L,W.M

def exact(xs):
    return tuple(map(L.num,xs))

def replay(raw,local,name,p0,p1,pol,phase):
    pp=p0,p1
    barepole,finite=0,0
    for rt,tab in raw[name].items():
        routes=tuple(tuple(sum(r[j]*pp[j][mu] for j in range(2)) for mu in range(4)) for r in rt)
        data=defaultdict(lambda:S.Integer(0))
        for (k,e),tensor in tab.items():
            val=sum(L.num(tensor[ix])*prod(z[j] for j,z in zip(ix,pol))
                    for ix in np.ndindex(tensor.shape) if tensor[ix]!=0)
            if val:
                data[k]+=val*prod(v**d for v,d in zip(p0+p1,e))
        r=F.reduce(routes,[(k,str(c)) for k,c in sorted(data.items()) if c]) if any(data.values()) else (0,0)
        barepole+=r[0]; finite+=r[1]
    sub={}
    for j,p in enumerate(pp):
        sub.update(zip(L.LEGS[j]["p"],[sum(L.num(k)*m for k,m in zip(r,p)) for r in L.A4]))
    if name in ("source-minus","bulk-plus","bulk-minus"):
        sub[L.LEGS[0]["D"]]=1
        sub.update(zip(L.LEGS[1]["V"],[sum(L.num(a)*b for a,b in zip(row,pol[0])) for row in L.A4]))
    elif name=="gluino-pair":
        for j,a in enumerate(pol):sub.update(zip(L.LEGS[j]["L"],a))
    else:
        assert name=="vector-antifield"
        sub.update(zip(L.LEGS[0]["L"],pol[0]))
        sub.update(zip(L.LEGS[1]["Vd"],[sum(L.num(a)*b for a,b in zip(row,pol[1])) for row in L.A4]))
    assert S.expand(barepole-local[name][0].xreplace(sub))==0,(name,barepole,local[name][0].xreplace(sub))
    hat=local[name][1].xreplace(sub)
    return tuple(S.expand(phase*x) for x in (barepole,finite,hat))

def vector_gradient(moms,ve):
    # Derivative of the signed S^3 Yang–Mills action in momentum leg 0.
    # Variation of the ordered second odd (V-antifield) slot cancels
    # the minus in s V^dd = -delta S/delta V.
    vals=[]
    for T in np.eye(4,dtype=int):
        vv=(T,*ve)
        x=0j
        for a,b,c in permutations(range(3)):
            f=(b-a)*(c-a)*(c-b)//2
            x+=-1j*f*(vv[a]@vv[c])*(moms[a]@vv[b])
        vals.append(x)
    return exact(vals)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--sample",type=int,default=0,choices=(0,1))
    p.add_argument("--spin",type=int,default=0,choices=(0,1))
    args=p.parse_args()
    (P,Q,R),(V,X),lam=P0.probe(args.sample,args.spin)
    suffix=P0.suffix(args.sample,args.spin)
    raw,local=W.raw()
    results={}
    sig=np.array([M.C4@G for G in M.GAM])
    for n,(m,v,q,w,sign) in enumerate(((Q,V,R,X,-1),(R,X,Q,V,1))):
        ec=np.einsum("m,mab->ab",v,sig)@lam
        # C_{remaining color, varied-vector color, exterior gluino color}.
        phases={name:sign*L.num(ec[j]) for name,j in (("source-minus",1),("bulk-minus",1),("bulk-plus",0))}
        for name,weight in phases.items():
            key=f"nonlinear-majorana-{n}-{name}"
            results[key]=replay(raw,local,name,tuple(P+m),tuple(q),(exact(w),),weight)
    vg=np.zeros(4,complex)
    for j in (0,1):vg[j]=-2*V@A.U.jrigid(j).terms[0].tensor@X
    results["nonlinear-gluino-pair"]=replay(raw,local,"gluino-pair",tuple(P),tuple(Q+R),(exact(lam),exact(vg)),1)
    ve=vector_gradient((-Q-R,Q,R),(V,X))
    results["nonlinear-vector-antifield"]=replay(raw,local,"vector-antifield",tuple(P),tuple(Q+R),(exact(lam),ve),1)
    for name,val in results.items():print(name,*val,flush=True)
    total=tuple(S.expand(sum(x[j] for x in results.values())) for j in range(3))
    print("lower total",*total,flush=True)
    dest=root/f"out/bb-g3-ordinary-lower-source-{suffix}.json"
    dest.write_text(json.dumps({k:list(map(str,v)) for k,v in (results|{"total":total}).items()},indent=2)+"\n")
if __name__=="__main__":
    main()
