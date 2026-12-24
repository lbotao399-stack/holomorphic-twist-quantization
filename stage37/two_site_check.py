"""Independent two-site Gaussian, Mellin-sector and source-tadpole checks."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from itertools import permutations,product
from math import prod
from pathlib import Path
import argparse,gzip,json
import sympy as s
from two_site_schwinger import HERE,determinant,numerator

def rows(p):
    with gzip.open(p,'rt') as fp:yield from map(json.loads,fp)

def validate(work):
    old=list(rows(HERE/'data/two_letter_gaussian.jsonl.gz'))
    small=json.loads((HERE/'two_letter_topologies.json').read_text())
    big=json.loads((HERE/'two_site_incidence.json').read_text())
    mapping=[next(i for i,g in enumerate(big) if all(g[k]==v for k,v in h.items())) for h in small]
    A,B,C=s.symbols('A B C');count=0
    @lru_cache(None)
    def sym(z):return s.sympify(z)
    for r in old:
        k=mapping[r['graph']]
        h=json.load(gzip.open(work/f'site_1_{k:03}.json.gz','rt'))
        actual={(c,'R' if c==m else m):sum(A**i*B**j*C**l*sym(v) for i,j,l,v in pol)
                for i1,i2,_,_,c,m,o1,o2,pol in h['moments'] if [i1,i2,o1,o2]==['b']*4}
        for key,(_,val) in r['entries'].items():
            assert s.expand(actual.get(tuple(key.split('/')),0)-sym(val))==0,(k,key)
            count+=1
    sectors=list(rows(HERE/'data/two_site_mellin_sectors.jsonl.gz'))
    masters=list(rows(HERE/'data/two_site_mellin_masters.jsonl.gz'))
    # Compare the rational transformed density with the original time polynomial
    # at a distinct rational point on each ordered cube, before the Mellin integral.
    # The (s+offset) factors include both the Jacobian and the bound max(u)^(-s).
    checked=0
    for j,(route,cut,mark,powers,expansion) in enumerate(masters):
        n=len(route);m=2+sum(powers)
        ratios=tuple(Q(i+2,2*i+5) for i in range(n-1))
        weights=tuple(1/prod(ratios[k:]) for k in range(n-1))
        # u_order[0]=1/(x0...xd), u_order[-1]=1/xd.
        determinant_terms=determinant(route)
        def value(times,face):
            times=list(times);times[cut]=face
            U=sum(times[a]*times[b]*cf for (a,b),cf in determinant_terms.items())
            assert U>0,(j,face)
            a=sum(u*v[0]**2 for u,v in zip(times,route));b=sum(u*v[0]*v[1] for u,v in zip(times,route));c=sum(u*v[1]**2 for u,v in zip(times,route))
            num=prod(z**power for z,power in zip((c,-b,a),powers))
            return num*(1 if mark is None else times[mark])/(2**sum(powers)*U**m)
        lhs=0
        for order in permutations(i for i in range(n) if i!=cut):
            times=[1]*n
            for i,v in zip(order,weights):times[i]=v
            lhs+=value(times,1)-(value(times,0) if mark is not None else 0)
        # Compare logarithmic measures: product of u_i on the left, x_i^{offset_i} on the right.
        lhs*=prod(weights)
        def mon(z):return prod(x**y for x,y in zip(ratios,z))
        rhs=0
        for idx,factor in expansion:
            mass,P,off,*_=sectors[idx]
            rhs+=Q(factor)*mon(off)/sum(v*mon(ex) for ex,v in P)**mass
        assert lhs==rhs,(j,lhs,rhs)
        checked+=1
    # Graph 1, boundary cut 2. The selected master has positive offsets in every
    # sector, so its Mellin constant is the ordinary integral at s=0.
    moment_key=[2,None,[2,0,0]]
    j=next(i for i,m in enumerate(masters) if m[0]==masters[0][0] and m[1:4]==moment_key)
    assert all(min(sectors[k][2])>0 for k,_ in masters[j][4])
    b,c,a,z=s.symbols('b c a z',positive=True)
    h=b*c/(b+c);after=-2/((b+c)**2*(4+h))
    # Three successive free times with lower limit 1 in the four parallel lines.
    assert s.simplify((-1)**3*s.diff(-2/((b+c)**2*(a+h)),a,3)+12/((b+c)**2*(a+h)**4))==0
    R=s.symbols('R',positive=True)
    scale=s.factor(after.subs({b:R*z,c:R*(1-z)})*R)
    primitive=s.log((4+R*z*(1-z))/R)/2
    assert s.simplify(s.diff(primitive,R)-scale)==0
    closed=s.expand_log(-s.integrate(s.log(5-z)-s.log(1-z),(z,0,s.Rational(1,2))),force=True).expand()
    oldvalue=sym(json.loads((HERE/'two_site_periods.json').read_text())['entries']['L2/R'][1])
    assert s.simplify(closed-oldvalue)==0
    # A self-contraction at the source has an independent loop momentum.
    q=s.symbols('q0:4');tau=s.symbols('tau',positive=True);tad=[]
    for seg,f,g,k,v in json.loads((HERE/'source_edges.json').read_text()):
        if v=='0':continue
        pol=s.Poly(sym(v),*q)
        def one_dim(degree):
            return (1+(-1)**degree)*s.gamma(s.Rational(degree+1,2))/(2*tau**s.Rational(degree+1,2))
        integrated=sum(cf*s.prod(one_dim(d) for d in mon) for mon,cf in pol.terms())
        assert integrated==0
        tad.append([seg,f,g,k,v,str(integrated)])
    report=dict(old_to_expanded=[i+1 for i in mapping],independent_gaussians=count,sector_density_checks=checked,
                first_graph_mellin_master=j,first_graph_boundary_2=str(closed),coincident_source_tadpoles=tad)
    (HERE/'two_site_checks.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('work',type=Path);validate(p.parse_args().work)
