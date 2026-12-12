#!/usr/bin/env python3
"""Direct nonlinear Ward sewing of the lower open-color ordinary source."""
import json
from pathlib import Path
import argparse
from collections import defaultdict
from importlib.machinery import SourceFileLoader
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name,str(H/f"{name}.py")).load_module()
C=load("check-open-derivative-g3-complete-box-cuts")
K=load("check-bb-g3-ordinary-lower-source")
I=load("integrate-open-derivative-barred-sectors")
G,L,F,M=C.G,C.L,C.MASTER,C.M

def jobs():
    A,B,P,Q,R=G.COLOR
    p,q,r=map(np.array,G.MOM)
    lam,V,W=map(np.array,G.POL)
    eps=C.OUT.O.eps
    sig=np.asarray([M.C4@G for G in M.GAM])
    for n,(k,v,ck,l,w,cw) in enumerate(((q,V,Q,r,W,R),(r,W,R,q,V,Q))):
        z=np.einsum("m,mab->ab",v,sig)@lam
        for d in (1,2,3):
            f=eps((d,ck,P))
            if not f:
                continue
            for name,spin in (("source-minus",1),("bulk-minus",1),("bulk-plus",0),("gauge-minus",1),("gauge-plus",0)):
                yield name,n,(p+k,l),(w,),f*z[spin],(A,B,d,cw)
    for d in (1,2,3):
        f=eps((d,Q,R))
        if not f:
            continue
        vg=np.zeros(4,complex)
        for j in (0,1):
            vg[j]=-2*(V@C.X.U.jrigid(j).terms[0].tensor@W)
        ve=np.array(tuple(map(complex,K.vector_gradient((-q-r,q,r),(V,W)))))
        assert all(ve==vgrad((-q-r,q,r),(V,W)))
        yield "gluino-pair",0,(p,q+r),(lam,vg),f,(A,B,P,d)
        yield "vector-antifield",0,(p,q+r),(lam,ve),f,(A,B,P,d)

def vgrad(mom,pol):
    a,b,c=mom
    v,w=pol
    return 1j*((v@w)*(b-c)+(v@(c-a))*w+(w@(a-b))*v)

def run():
    rows={}
    for name,n,mom,pol,coef,colors in jobs():
        graph=[]
        tab=defaultdict(lambda:defaultdict(complex))
        for key,src,seq,ext in C.census(box_only=False,order=2):
            if key!=name:
                continue
            r=C.CutRing(ext,mom,pol,coef,colors,box_only=False)
            r.run(src,seq,ext,order=2)
            for rt,t in sorted(r.rows.items()):
                route=tuple(sorted(tuple(map(int,v)) for v in np.asarray(rt)@mom))
                assert len(set(route))<=3
                data={k:L.num(z) for k,z in sorted(t.items()) if z}
                if not data:
                    continue
                graph.append((src.name,[v.name for v in seq],route))
                for k,z in t.items():
                    tab[route][k]+=z
        rec=[]
        P,V=S.S.Zero,S.S.Zero
        for rt,raw in sorted(tab.items()):
            poly=tuple((k,str(L.num(z))) for k,z in sorted(raw.items()) if z)
            if not poly:
                continue
            p,f=F.reduce(rt,poly)
            P+=p
            V+=f
            fam=I.moments(poly,len(rt))
            assert S.expand(I.exact_pole(rt,fam)-p)==0
            masters={}
            for k in f.free_symbols:
                if k not in F.MASTER:
                    continue
                qq=F.MASTER[k]
                masters[k]=sum(I.integrate(qq,I.moments([((0,0,0,0),"1")],len(qq)),40,1)[1].values())
            err=abs(sum(I.integrate(rt,fam,40,1)[1].values())-complex(f.subs(F.LOG,0).xreplace(masters)))
            assert err<1e-8,(name,rt,err)
            rec.append(dict(routes=rt,pole=str(p),barred_finite=str(f),max_deviation=float(err)))
        P,V=S.expand(P),S.expand(V)
        assert V.coeff(F.LOG)==P
        rows[f"{name}-{n}"]=dict(family=name,pole=str(P),barred_finite=str(V),records=rec,wick_layout=graph)
        print(name,n,len(rec),P,V,flush=True)
    return rows

def main():
    p=argparse.ArgumentParser()
    p.add_argument("output",type=Path)
    a=p.parse_args()
    r=run()
    up=json.loads((H/"out/open-relative-g3-additional-upper/summary.json").read_text())["subtotal"]
    total={}
    for key in ("pole","barred_finite"):
        low=S.expand(sum(S.sympify(v[key]) for v in r.values()))
        s=S.expand(low+S.sympify(up[key]))
        total[key]=str(low),str(s)
        print(key,"lower",low,"upper plus lower",s,flush=True)
    ptotal=S.sympify(total["pole"][1])
    ftotal=S.sympify(total["barred_finite"][1])
    assert ptotal==-7+S.I
    assert {str(x) for x in ftotal.free_symbols}=={"log_mu2","triangle_6_6_20"}
    assert S.expand(ftotal).coeff(S.Symbol("triangle_6_6_20"))==S.Rational(213,2)-32*S.I
    a.output.write_text(json.dumps(dict(rows=r,subtotals=total),indent=2)+"\n")
if __name__=="__main__":main()
