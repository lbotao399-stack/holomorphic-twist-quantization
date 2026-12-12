#!/usr/bin/env python3
"""Direct dimensionally regulated simplex finite integral, without master reduction."""
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from math import factorial
from pathlib import Path
import argparse
import json
import numpy as np
import sympy as S

GAUSS_CACHE={}
def heat_powers(terms):
    """Coefficients of exp((1/4t)Laplacian) applied to the numerator."""
    vals=[terms]
    j=0
    while vals[-1]:
        j+=1
        out=defaultdict(complex)
        for k,c in vals[-1].items():
            for i,m in enumerate(k):
                if m>=2:
                    j0=k[:i]+(m-2,)+k[i+1:]
                    out[j0]+=c*m*(m-1)/(4*j)
        vals.append({k:v for k,v in out.items() if v})
    return vals[:-1]

def nodes(n,ndim):
    key=(n,ndim)
    if key not in GAUSS_CACHE:
        t,w=np.polynomial.legendre.leggauss(n)
        coords=[g.reshape(-1) for g in np.meshgrid(*([(1+t)/2]*ndim),indexing="ij")]
        weights=np.prod(np.meshgrid(*([w/2]*ndim),indexing="ij"),axis=0).reshape(-1)
        weights=weights*np.prod([2*g for g in coords],axis=0)
        coords=[g*g for g in coords]
        # Map an ordered auxiliary cube to a sector where the first
        # simplex variable is largest. Order the others too, to unfold corners.
        seq=[np.ones_like(weights)]
        for g in coords:
            seq.append(seq[-1]*g)
        norm=sum(seq)
        measure=weights*np.prod([g**(ndim-i-1) for i,g in enumerate(coords)],axis=0)/norm**(ndim+1)
        GAUSS_CACHE[key]=(np.array(seq)/norm,measure)
    return GAUSS_CACHE[key]

def simplex(routes,terms,n):
    N=len(routes)
    routes=np.array(routes,dtype=float)
    ds=np.sum((routes[:,None,:]-routes[None,:,:])**2,axis=2)
    hp=heat_powers(terms)
    x,measure=nodes(n,N-1)
    pole=finite=0j
    # Combine orientation sectors at the integrand level. At these
    # strictly Euclidean invariants the mass is positive on the open sectors.
    from itertools import permutations
    max_power=[max(k[j] for k in terms) for j in range(4)]
    for order in permutations(range(N)):
        r=routes[list(order)]
        d=ds[np.ix_(order,order)]
        mass=sum(d[i,j]*x[i]*x[j] for i in range(N) for j in range(i+1,N))
        shift=-r.T@x
        moment=[]
        for k,vals in enumerate(shift):
            z=[np.ones_like(vals)]
            for j in range(max_power[k]):
                z.append(z[-1]*vals)
            moment.append(z)
        log=np.log(mass)
        local=0j
        val=0j
        for j,p in enumerate(hp):
            y=sum(c*moment[0][k[0]]*moment[1][k[1]]*moment[2][k[2]]*moment[3][k[3]] for k,c in p.items())
            z=N-2-j
            if z>0:
                val+=y*factorial(z-1)/mass**z
            elif z==0:
                local+=y
                val-=y*log
            else:
                assert z==-1
                local-=mass*y
                val+=mass*(log-1)*y
        pole+=np.sum(measure*local)
        finite+=np.sum(measure*val)
    return pole,finite

@lru_cache(None)
def scalar(r,n):
    return simplex(r,{(0,0,0,0):1},n)[1]

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("raw",type=Path);ap.add_argument("journal",type=Path);ap.add_argument("dest",type=Path)
    ap.add_argument("--orders",type=int,nargs="+",default=[9,14,20])
    ap.add_argument("--sample",type=int,default=0)
    ap.add_argument("--tolerance",type=float,default=1e-6)
    a=ap.parse_args()
    h,r,p,f,masters=sorted((json.loads(line) for line in a.journal.read_text().splitlines()),
                           key=lambda j:j[1])[a.sample]
    raw=a.raw.read_bytes()
    assert h==sha256(raw).hexdigest()
    row=next(n for rr,n,_ in json.loads(raw)["pinched_rows"] if r==rr)
    num={tuple(k):complex(S.sympify(v)) for k,v in row}
    exact=S.sympify(f)
    mu=S.Symbol("log_mu2")
    free={k:tuple(map(tuple,masters[str(k)])) for k in exact.free_symbols if k!=mu}
    constant=complex(exact.subs({k:0 for k in exact.free_symbols}))
    coef={k:complex(exact.coeff(k)) for k in free}
    report=[]
    for order in a.orders:
        pp,ff=simplex(tuple(map(tuple,r)),num,order)
        reduced=constant+sum(c*scalar(free[z],max(order,16)) for z,c in coef.items())
        err=abs(ff-reduced)
        pole_err=abs(pp-complex(S.sympify(p)))
        report.append({"order":order,"direct":str(ff),"reduced":str(reduced),"deviation":err,"pole_deviation":pole_err})
        print("order",order,"direct",ff,"master",reduced,"diff",err,"pole error",pole_err,flush=True)
    assert report[-1]["deviation"]<a.tolerance,report[-1]
    assert report[-1]["pole_deviation"]<a.tolerance,report[-1]
    a.dest.write_text(json.dumps({"route":r,"pole":p,"report":report},indent=1)+"\n")
if __name__=="__main__":main()
