"""Evaluate the homogeneous two-site Gaussian moments as convergent proper-time series.

The Mellin variable s transforms the actual upper edge bound T. In an ordered
proper-time sector, the remaining factors are monomials times 1/P(x)^m on
the unit cube. Each term in the uniformly convergent expansion has elementary
Mellin integral (a product of reciprocals). This also retains finite boundary
terms of the common edge window. Power and logarithmic terms are separate
from the zero-power, zero-log coefficient.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations,permutations
from math import comb,factorial,prod
from pathlib import Path
import argparse,gzip,json
import sympy as sp
HERE=Path(__file__).resolve().parent

def determinant(route):
    return {(i,j):(v[0]*w[1]-v[1]*w[0])**2 for (i,v),(j,w) in combinations(enumerate(route),2)
            if v[0]*w[1]!=v[1]*w[0]}

def count_exp(monomial,order):
    return tuple(sum(monomial.count(i) for i in order[:j+1]) for j in range(len(order)))

def multiply(a,b):
    out=Counter()
    for x,h in a.items():
        for y,k in b.items():out[tuple(i+j for i,j in zip(x,y))]+=h*k
    return {k:v for k,v in out.items() if v}

def numerator(route,powers,mark):
    unit={():1}
    for p,weights in zip(powers,([r[1]**2 for r in route],[-r[0]*r[1] for r in route],[r[0]**2 for r in route])):
        for _ in range(p):
            nxt=Counter()
            for k,x in unit.items():
                for i,y in enumerate(weights):
                    if y:nxt[tuple(sorted((*k,i)))]+=x*y
            unit=nxt
    if mark is not None:return {tuple(sorted((*k,mark))):v for k,v in unit.items()}
    return unit

def sectors(route,cut,mark,powers):
    n=len(route);num=numerator(route,powers,mark);mass=2+sum(powers);records=Counter()
    for face in ((1,) if mark is None else (1,0)):
        dterms={k:v for k,v in determinant(route).items() if face or cut not in k}
        # Every nonzero contact in this computation still damps both loops.
        assert dterms, (route,cut,mark)
        for order in permutations(i for i in range(n) if i!=cut):
            den={count_exp(k,order):v for k,v in dterms.items()}
            # At cut time 1 two different monomials can have the same exponents.
            assert len(den)==len(dterms)
            leading=tuple(max(k[i] for k in den) for i in range(n-1))
            assert leading in den
            P=tuple(sorted((tuple(a-b for a,b in zip(leading,k)),v) for k,v in den.items()))
            for mon,coef in num.items():
                if not face and cut in mon:continue
                degree=count_exp(mon,order)
                offset=tuple(mass*k-d-i-1 for i,(k,d) in enumerate(zip(leading,degree)))
                records[mass,P,offset]+=(1 if face else -1)*coef
    return {k:Q(a,2**sum(powers)) for k,a in records.items() if a}

@lru_cache(None)
def coefficient(offset,pole,order):
    """Coefficient of (s-pole)^order in product_i 1/(s+offset_i)."""
    values=[x+pole for x in offset];n=values.count(0)+order
    if n<0:return Q(0)
    terms=[Q(1)]+[Q(0)]*n
    for d in (i for i in values if i):
        terms=[sum(a*Q((-1)**(j-k),d**(j-k+1)) for k,a in enumerate(terms[:j+1])) for j in range(n+1)]
    return terms[n]

@lru_cache(100000)
def partial(mass,P,offset,n):
    # Constant coefficient of the nth summand at s=0; other residues
    # follow by changing the last two arguments of coefficient().
    C=sum(v for _,v in P);d=len(offset)
    q=Counter({(0,)*d:C})
    for k,v in P:q[k]-=v
    running={(0,)*d:1}
    for _ in range(n):running=multiply(running,q)
    return Q(comb(mass+n-1,n),C**(mass+n))*sum(a*coefficient(tuple(i+j for i,j in zip(offset,k)),0,0) for k,a in running.items())

def make(work):
    raw=sorted(work.glob('site_*.json.gz')); catalog=json.load((HERE/'two_site_incidence.json').open())
    assert len(raw)==2*len(catalog)
    formulas={};masters={};amps=[];coverage=Counter()
    for path in raw:
        row=json.load(gzip.open(path,'rt'));route=tuple(map(tuple,row['route']));n=len(route);seg=row['segment']
        idx=row['index'];assert row['graph']==catalog[idx]
        coverage[seg,'input_placements']+=row['placements_and_inputs'];coverage[seg,'moments']+=len(row['moments'])
        for a,b,x,y,c,m,fo,go,mom in row['moments']:
            terms=[]
            for i,j,k,val in mom:
                key=(route,int(c[1:]),None if c==m else int(m[1:]),(i,j,k))
                if key not in masters:
                    result=sectors(*key)
                    kernel=[]
                    for entry,scale in result.items():
                        if entry not in formulas:formulas[entry]=len(formulas)
                        kernel.append([formulas[entry],str(scale)])
                    masters[key]=(len(masters),kernel)
                terms.append([masters[key][0],val])
            amps.append([seg,idx,a,b,x,y,c,m,fo,go,terms])
    def save(name,rows):
        with gzip.GzipFile(filename=str(HERE/'data'/(name+'.jsonl.gz')),mode='wb',mtime=0) as fp:
            for r in rows:fp.write((json.dumps(r,separators=(',',':'))+'\n').encode())
    save('two_site_mellin_sectors',([mass,P,off,str(partial(mass,P,off,0)),str(partial(mass,P,off,1))] for mass,P,off in formulas))
    save('two_site_mellin_masters',([*key,records] for key,(idx,records) in masters.items()))
    save('two_site_mellin_amplitudes',amps)
    print('coverage',coverage,'masters',len(masters),'Mellin sectors',len(formulas),flush=True)
    (HERE/'two_site_counts.json').write_text(json.dumps(dict(diagrams=len(catalog),inputs={s:coverage[s,'input_placements'] for s in (1,2)},nonzero_moments={s:coverage[s,'moments'] for s in (1,2)},masters=len(masters),sectors=len(formulas)),indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);a=p.parse_args();make(a.input)
