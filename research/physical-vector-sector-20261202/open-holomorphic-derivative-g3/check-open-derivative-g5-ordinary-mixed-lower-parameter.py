#!/usr/bin/env python3
"""Direct simplex audit of a three-to-five-shift numerator with one doubled denominator."""
import argparse
from collections import Counter
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from math import factorial, fsum
from pathlib import Path
import json
import numpy as np
import sympy as S
H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
M=load("reduce-open-derivative-g5-ordinary-mixed-upper")
P=load("check-open-derivative-g5-ordinary-vector-pentagon-parameter")

def horner(terms,vars):
    groups={}
    for e,c in terms.items():groups.setdefault(e[0],{})[e[1:]]=c
    if len(vars)==1:
        sub={i:terms[()] for i,terms in groups.items()}
    else:
        sub={i:horner(g,vars[1:]) for i,g in groups.items()}
    j=max(sub)
    out=sub[j]
    for k in range(j-1,-1,-1):
        out=out*vars[0]+sub.get(k,0)
    return out

def simplex(routes,terms,n):
    count=Counter(routes)
    u=tuple(count)
    N=len(u)
    assert 3<=N<=5 and len(routes)==N+1
    double=next(r for r,p in count.items() if p==2)
    # Translate the doubled line to the origin before any floating operations,
    # so exact soft-limit cancellation is not a subtraction at mesh points.
    coef={}
    for e,c in terms:
        for j,f in M.C.X.translated_monomial(e,double):
            coef[j]=coef.get(j,S.S.Zero)+c*f
    assert coef.get((0,0,0,0),0)==0
    hp=P.heat_powers({k:complex(c) for k,c in coef.items() if c})
    v=np.array([tuple(x-y for x,y in zip(r,double)) for r in u],dtype=float)
    ds=np.sum((v[:,None]-v[None,:])**2,axis=2)
    t,w=np.polynomial.legendre.leggauss(n)
    x,w=(t+1)/2,w/2
    d=N-1
    b=[q.ravel() for q in np.meshgrid(*([x]*(d-1)),indexing="ij")]
    bweight=np.prod(np.meshgrid(*([w]*(d-1)),indexing="ij"),axis=0).ravel()
    total=0j
    radii=[len(routes)-2-j for j in range(len(hp))]
    assert min(radii)>0
    # Split by the largest and second-largest simplex coordinates.
    # In a chart, their unnormalized coordinates are 1 and q;
    # the remaining coordinates are q*y_i, with q,y_i in [0,1].
    # The Jacobian is q**(N-2)/sum(a)**N, so the common corner
    # scale is explicit rather than hidden in small mesh coordinates.
    for major in range(N):
        for second in range(N):
            if second==major:continue
            minor=[i for i in range(N) if i not in (major,second)]
            for q,g in zip(x,w):
                a=[1]*N
                a[second]=q
                for i,z in zip(minor,b):a[i]=q*z
                den=sum(a)
                a=[z/den for z in a]
                weight=g*bweight*q**(N-2)/den**N * a[u.index(double)]
                delta=sum(ds[i,j]*a[i]*a[j] for i in range(N) for j in range(i+1,N))
                vars=[-sum(v[i,k]*a[i] for i in range(N)) for k in range(4)]
                val=sum(horner(p,vars)*factorial(k-1)/delta**k for p,k in zip(hp,radii))
                total+=np.sum(weight*val)
    return total

def make_certificate(raw,journal,sample):
    content=raw.read_bytes()
    h,row=[json.loads(l) for l in journal.read_text().splitlines()][sample]
    assert h==sha256(content).hexdigest()
    ch,j,r,pole,finite,masters,_=row
    key=ch,j,tuple(map(tuple,r))
    data,_=M.grouped(raw)
    return {"raw_sha256":h,"route":r,"channel":ch,"slot":j,"pole":pole,
            "finite":finite,"masters":masters,
            "numerator":[[e,str(z)] for e,z in data[key][0]]}

def audit(rec,orders,dest,minimum_master_order):
    num=tuple((tuple(e),S.sympify(z)) for e,z in rec["numerator"])
    r=tuple(map(tuple,rec["route"]))
    assert rec["pole"]=="0"
    f=S.sympify(rec["finite"]);mu=S.Symbol("log_mu2")
    terms={k:tuple(map(tuple,rec["masters"][k.name])) for k in f.free_symbols if k!=mu}
    weights={k:complex(f.coeff(k)) for k in terms}
    b=complex(f.subs({k:0 for k in f.free_symbols}))
    assert f.coeff(mu)==0 and terms
    results=[]
    for n in orders:
        d=simplex(r,num,n)
        master_order=max(n,minimum_master_order)
        y=[b,*[weights[k]*P.scalar(v,master_order) for k,v in terms.items()]]
        q=complex(fsum(v.real for v in y),fsum(v.imag for v in y))
        ans={"order":n,"master_order":master_order,"direct":str(d),"reduced":str(q),"absolute_difference":float(abs(d-q))}
        print(ans,flush=True)
        results.append(ans)
        dest.write_text(json.dumps({"route":r,"channel":rec["channel"],"slot":rec["slot"],
                                    "raw_sha256":rec["raw_sha256"],
                                    "raw_numerator_monomials":len(num),"comparison":results},indent=1)+"\n")
    assert results[-1]["absolute_difference"]<5e-7,results[-1]

def main():
    p=argparse.ArgumentParser()
    p.add_argument("certificate",type=Path);p.add_argument("dest",type=Path)
    p.add_argument("--raw",type=Path);p.add_argument("--journal",type=Path)
    p.add_argument("--orders",nargs="+",type=int,default=[6,9,12,15])
    p.add_argument("--master-order",type=int,default=30)
    p.add_argument("--sample",type=int,default=0)
    a=p.parse_args()
    if a.raw:
        assert a.journal
        rec=make_certificate(a.raw,a.journal,a.sample)
        a.certificate.write_text(json.dumps(rec,separators=(",",":"))+"\n")
    else:
        rec=json.loads(a.certificate.read_text())
    audit(rec,a.orders,a.dest,a.master_order)
if __name__=="__main__":main()
