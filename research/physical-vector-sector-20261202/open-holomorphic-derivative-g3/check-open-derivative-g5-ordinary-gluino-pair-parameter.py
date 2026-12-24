#!/usr/bin/env python3
"""Direct six-shift simplex control of one finite two-gluino numerator."""
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from math import factorial,fsum
from pathlib import Path
from collections import defaultdict
import argparse,json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
J=load("check-open-derivative-g5-mixed-upper-integer")
P=load("check-open-derivative-g5-ordinary-mixed-upper-parameter")
A=load("fast-open-derivative-g5-mixed-upper-laurent")
A.install()
F=A.F

def simplex(routes,terms,n):
    N=len(routes)
    assert N==6 and len(set(routes))==N and routes[0]==(0,0,0,0)
    hp=P.P.heat_powers({k:complex(c) for k,c in terms})
    r=np.array(routes,dtype=float)
    ds=np.sum((r[:,None]-r[None,:])**2,axis=2)
    t,w=np.polynomial.legendre.leggauss(n)
    x,w=(t+1)/2,w/2
    b=[q.ravel() for q in np.meshgrid(*([x]*(N-2)),indexing='ij')]
    bw=np.prod(np.meshgrid(*([w]*(N-2)),indexing='ij'),axis=0).ravel()
    radii=[N-2-j for j in range(len(hp))]
    assert min(radii)>0
    total=0j
    for major in range(N):
        for second in range(N):
            if second==major:continue
            minor=[j for j in range(N) if j not in (major,second)]
            for q,g in zip(x,w):
                a=[1]*N
                a[second]=q
                for j,z in zip(minor,b):a[j]=q*z
                den=sum(a)
                a=[z/den for z in a]
                delta=sum(ds[i,j]*a[i]*a[j] for i in range(N) for j in range(i+1,N))
                mu=[-sum(r[i,k]*a[i] for i in range(N)) for k in range(4)]
                poly=sum(P.horner(s,mu)*factorial(k-1)/delta**k for s,k in zip(hp,radii))
                total+=np.sum(g*bw*q**(N-2)*poly/den**N)
    return total

def complete_lines(path):
    b=path.read_bytes()
    if not b.endswith(b"\n"):b=b[:b.rfind(b"\n")+1]
    return b

def main():
    a=argparse.ArgumentParser()
    for k in ("journal","certificate","receipt"):a.add_argument(k,type=Path)
    a.add_argument("--orders",nargs='+',type=int,default=(5,8,11,14))
    o=a.parse_args()
    raw=complete_lines(o.journal)
    rows=[r for l in raw.splitlines() for _,r in [json.loads(l)] if r[4]]
    choices=sorted((len(ts),j,w,r,ts) for j,w,_,_,rs in rows for r,ts in rs
                   if len(ts)>20 and len(set(map(tuple,r)))==6)
    assert choices
    _,slot,word,rou,ts=choices[0]
    r=tuple(map(tuple,rou))
    terms=tuple((tuple(e),S.sympify(z)) for e,z in ts)
    pieces=A.R.pinches(r)
    p=f=S.S.Zero
    for q,v in pieces:
        pole,finite=F.reduce(q,terms)
        p+=v*pole;f+=v*finite
    f=S.expand(f)
    assert S.expand(p)==0 and f.coeff(F.LOG)==0
    rep={s.name:F.MASTER[s] for s in f.free_symbols}
    ef={s:complex(f.coeff(s)) for s in f.free_symbols}
    const=complex(f.subs(dict.fromkeys(f.free_symbols,0)))
    vals=[const,*[z*P.P.scalar(tuple(map(tuple,rep[s.name])),30) for s,z in sorted(ef.items(),key=lambda q:q[0].name)]]
    reduced=complex(fsum(v.real for v in vals),fsum(v.imag for v in vals))
    d={"prefix_sha256":sha256(raw).hexdigest(),"slot":slot,"word":word,"route":r,
       "numerator":ts,"exact_signed_finite":str(f),"masters":rep,"pole":"0","signed_numeric":str(reduced),
       "affine_weights":[[q,str(w)] for q,w in pieces]}
    o.certificate.write_text(json.dumps(d,separators=(',',':'))+'\n')
    checks=[]
    for n in o.orders:
        direct=simplex(r,terms,n)
        checks.append({"n":n,"direct":str(direct),"reduced":str(reduced),"difference":abs(direct-reduced)})
        print(checks[-1],flush=True)
    assert checks[-1]["difference"]<5e-7,checks[-1]
    o.receipt.write_text(json.dumps({"checks":checks,"raw_monomials":len(ts),"literal_finite":str(-reduced/4),"route":r,
                       "word":word,"slot":slot},indent=2)+'\n')

if __name__=='__main__':main()
