#!/usr/bin/env python3
"""Direct cubic and quadratic ordinary bulk sewing for the contracted bb g^3 probe."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import permutations,product
from pathlib import Path
from math import prod
import argparse,json
import numpy as np
import sympy as S
root=Path(__file__).resolve().parent
P0=SourceFileLoader("bb_g3_inputs",str(root/"bb-g3-probe-data.py")).load_module()
C=SourceFileLoader("bb_box_check",str(root/"check-bb-g3-ordinary-box-cut.py")).load_module()
K=SourceFileLoader("bb_finite_masters",str(root/"bmhv-routed-finite-masters.py")).load_module()
D=SourceFileLoader("bulk_configs",str(root/"check-bmhv-ordinary-cubic-bulk-projection.py")).load_module()
H=SourceFileLoader("upper_taylor",str(root/"check-bb-g3-ordinary-upper-hats.py")).load_module()
A,B,L,M=C.A,C.B,C.L,C.M

class Raw(B.Ring):
    def __init__(self,ext,mom,pol):
        super().__init__(M.Model,A.U.G.Numerator(mom))
        self.mom,self.pol=mom,pol
        self.data=defaultdict(lambda:defaultdict(complex))
    def evaluate(self,terms,legs,lines,assign,ext,results):
        c=self.colour(terms,lines,assign,ext)
        if c is None:return
        w=C.C.weights(c[1],3)[0]
        if not w:return
        RT=np.zeros((len(terms),3),dtype=int)
        for (i,_),j in assign.items():
            if i:RT[i:,j]+=1
        rt=tuple(sorted(tuple(map(int,x)) for x in RT@self.mom))
        out=defaultdict(lambda:defaultdict(dict))
        super().evaluate(terms,legs,lines,assign,ext,out)
        for (_,k),vals in out.get(c[1],{}).items():
            if 0 not in vals:continue
            a=vals[0]
            for p in self.pol:a=np.tensordot(a,p,axes=(0,0))
            self.data[rt][k]+=w*a

def ordinary(mom,polar):
    data={}
    for which in ("Euler","rigid"):
        fp=np.array((0,1,0,0)) if which=="Euler" else M.f_part()[0].tensor@(-mom[0])
        pols=(fp,*polar)
        ext=[(x,j,"CDE"[j]) for j,x in enumerate(("L" if which=="Euler" else "Vd","L","V"))]
        families=D.configs(which)
        items={}
        for fam,variants,w in families:
            raw=defaultdict(lambda:defaultdict(complex))
            p0,h=0j,0j
            for src,seq in variants:
                order=sum(v.order for v in seq)
                rr=Raw(ext,mom,pols)
                rr.run(src,seq,ext,order=order)
                rh=H.Check(mom,pols,1)
                rh.run(src,seq,ext,order=order)
                p0+=rh.pole
                h+=rh.hat_finite
                for rt,data_row in rr.data.items():
                    for k,z in data_row.items():raw[rt][k]+=z
            p,f=0,0
            for rt,table in raw.items():
                d=[(k,str(L.num(z))) for k,z in table.items() if z!=0]
                if not d: continue
                a,b=K.reduce(rt,d)
                p+=a
                f+=b
            p,f,h=S.expand(w*p),S.expand(w*f),w*L.num(h)
            assert p==w*L.num(p0),(which,fam,p,w*L.num(p0))
            items[fam]=p,f,h
        data[which]=items
    return data

def tree_insert(op,mom,pol,kind):
    ans=0j
    for x in op.terms:
        if len(x.slots)!=len(kind) or x.order!=1:
            continue
        for s in permutations(range(len(kind))):
            if any(t.f!=kind[j] for t,j in zip(x.slots,s)):continue
            colors={t.col:j+1 for t,j in zip(x.slots,s)}
            cw=0
            for l in (1,2,3):
                vals=colors|{"_source":l}
                factors=[]
                for n in x.colour:
                    if n[0]=="d":factors.append(int(vals[n[1]]==vals[n[2]]))
                    else:factors.append(C.C.structure(*(vals[z] for z in n)))
                cw+=prod(factors)
            if not cw:continue
            a=x.tensor
            for t,j in zip(x.slots,s):
                a=np.tensordot(a,pol[j],axes=(0,0)) if t.axis() else a*pol[j]
            for j in x.mom_slots:a=np.tensordot(a,mom[s[j]],axes=(0,0))
            ans+=cw*a
    return L.num(ans)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--sample",type=int,default=0,choices=(0,1))
    p.add_argument("--spin",type=int,default=0,choices=(0,1))
    args=p.parse_args()
    (P,Q,R),(V,X),lam=P0.probe(args.sample,args.spin)
    suffix=P0.suffix(args.sample,args.spin)
    FF=A.contract_source(M.product(M.f_part("A"),M.f_part("B"),"ff"))
    n=B.Term([B.Slot("D","r")],np.array(2*M.KS),colour=[("d","r","B")],name="minus_antifield")
    FD=A.contract_source(M.product(M.f_part("A"),[n],"fd"))
    v=M.QV_bar_spinor()@lam
    sig=np.array([M.C4@G for G in M.GAM])
    el=(1j*np.einsum("m,mab->ab",P,sig)@lam)[1]
    ff=tree_insert(FF,(P,Q,R),(v,V,X),("V","V","V"))
    fd=tree_insert(FD,(P,Q,R),(el,V,X),("D","V","V"))
    f1,f2=[L.num(a@M.f_part()[0].tensor@b) for a,b in ((V,Q),(X,R))]
    t1,t2=[L.num((np.einsum("m,mab->ab",u,sig)@lam)[1]) for u in (V,X)]
    assert S.expand(ff+fd-2*f2*t1+2*f1*t2)==0,(ff,fd,f1,f2,t1,t2)
    scale=S.log(int(P@P))
    total={"quadratic":(2*(ff+fd),2*(ff*(2+K.LOG-scale)+fd*(1+K.LOG-scale)),S.Integer(0))}
    for j,(v_mom,v_pol,fs,sgn) in enumerate(((Q,V,f2,1),(R,X,f1,-1))):
        rows=ordinary(np.array((-P-v_mom,P,v_mom)),(lam,v_pol))
        for which,tmp in rows.items():
            for fam,x in tmp.items():
                factor=2*fs*sgn*(1 if which=="Euler" else -1)
                total[f"{j}-{which}-{fam}"]=tuple(S.expand(factor*r) for r in x)
    for k,v in total.items():print(k,*v,flush=True)
    u=tuple(S.expand(sum(v[j] for v in total.values())) for j in range(3))
    print("total",*u,flush=True)
    (root/f"out/bb-g3-ordinary-bulk-sewing-{suffix}.json").write_text(json.dumps(
        {k:list(map(str,v)) for k,v in (total|{"total":u}).items()},indent=2)+"\n")
if __name__=="__main__":
    main()
