#!/usr/bin/env python3
"""Apply the projected classical variation to the bare mixed row in SU(2)."""
from argparse import ArgumentParser
from collections import defaultdict, Counter
from hashlib import sha256
from itertools import product
from math import factorial
from pathlib import Path
import json

import sympy as S

from check_two_derivative_su2 import eps

COLORS=range(1,4)
BASE_CHARS=('Lb0','Lb1','Vp2','Vp3')

def form(modes):
    if len(set(modes))!=len(modes):
        return None,0
    return tuple(sorted(modes)),(-1)**sum(x>y for i,x in enumerate(modes) for y in modes[i+1:])

def local_rows(raw,nvec):
    # A mode is (adjoint color, dotted component, number of + jets, number of - jets).
    ext=2+nvec
    fields=tuple(S.Symbol(f'{name}_{i}') for name in BASE_CHARS[:ext] for i in range(2))
    momenta=tuple(S.Symbol(f'pp{j}_{i}') for j in range(ext) for i in range(2))
    out=defaultdict(lambda:S.S.Zero)
    data=json.loads(raw)
    for labels,(pole,fin) in data.get('rows',data.get('nonzero_rows')):
        assert pole=='0' and len(labels)==2+ext
        a,b,*letter_colors=labels
        for ex,k in S.Poly(fin,*fields,*momenta).terms():
            expected=1 if nvec==1 else 0
            assert sum(ex[2*ext:])==expected
            assert all(sum(ex[2*i:2*i+2])==1 for i in range(ext))
            modes=tuple((c,ex[2*j+1],*ex[2*(ext+j):2*(ext+j+1)]) for j,c in enumerate(letter_colors))
            l1,l2,*v=modes
            if l1 < l2:
                out[a,b,tuple(sorted(v)),(l1,l2)]+=k/((S.I**expected)*factorial(nvec))
    return {key:v for key,v in out.items() if v}

def varied(terms,order):
    rows=defaultdict(lambda:S.S.Zero)
    for (a,b,v,l),coef in terms.items():
        for j,m in enumerate(v):
            nl,s=form((m,*l))
            if s:
                rows[order,a,b,v[:j]+v[j+1:],nl]+=-2*s*coef
    return {key:v for key,v in rows.items() if v}

def inverse(terms):
    # Negative of the elementary doublet homotopy. A closure check is
    # required before interpreting this as a finite seed.
    out=defaultdict(lambda:S.S.Zero)
    for (a,b,v,l),coef in terms.items():
        for j,m in enumerate(l):
            k=a,b,tuple(sorted((*v,m))),l[:j]+l[j+1:]
            out[k]+=coef*S.Rational((-1)**j,2*(len(v)+len(l)))
    return {key:v for key,v in out.items() if v}

def reduce_eom(terms):
    # Eliminate only the one derivative present in the varied cubic row.
    out=defaultdict(lambda:S.S.Zero)
    rewrites=0
    for (g,a,b,v,l),coef in terms.items():
        bad=[j for j,m in enumerate(l) if m[1:]==(1,1,0)]
        if not bad:
            out[g,a,b,v,l]+=coef
            continue
        assert len(bad)==1 and g==3 and not v
        j,=bad
        c=l[j][0]
        modes,sign=form(l[:j]+((c,0,0,1),)+l[j+1:])
        if sign:
            out[g,a,b,v,modes]+=sign*coef
        for d,e in product(COLORS,repeat=2):
            for p,k,sgn in ((0,1,-1),(1,0,1)):
                modes,sign=form(l[:j]+((e,k,0,0),)+l[j+1:])
                if sign and eps(c,d,e):
                    out[g+1,a,b,((d,p,0,0),),modes]+=sign*sgn*eps(c,d,e)*coef
        rewrites+=1
    return {key:v for key,v in out.items() if v},rewrites

def main():
    p=ArgumentParser(description=__doc__)
    for n in ('cubic','quartic','output'):
        p.add_argument(n,type=Path)
    p.add_argument('--include-seed',action='store_true')
    a=p.parse_args()
    raw=[q.read_bytes() for q in (a.cubic,a.quartic)]
    local=[local_rows(q,n) for n,q in enumerate(raw,1)]
    var={}
    for g,q in enumerate(local,3):
        var.update(varied(q,g))
    reduced,n=reduce_eom(var)
    assert not var and not reduced
    normalized_seeds=[]
    for g,q in enumerate(local,3):
        seed=inverse(q)
        norms=varied(seed,g)
        expected={(g,*k):-v for k,v in q.items()}
        assert norms==expected
        normalized_seeds.append(seed)
    seeds=[[[g,*k],str(v)] for g,rows in enumerate(normalized_seeds,3) for k,v in sorted(rows.items())]
    out={
        'scope':'Diagnostic: vary the projected bare mixed row, without choosing its finite pair counterterm.',
        'input_sha256':[sha256(b).hexdigest() for b in raw],
        'local_monomial_counts':[len(row) for row in local],
        'unreduced_nonzero_monomials':dict(sorted(Counter(k[0] for k in var).items())),
        'divergence_substitutions':n,
        'reduced_nonzero_monomials':dict(sorted(Counter(k[0] for k in reduced).items())),
        'finite_seed_monomial_counts':[len(row) for row in normalized_seeds],
        'seed_variation_exact_checks':sum(len(r) for r in local),
        'finite_seed_rows_sha256':sha256(json.dumps(seeds,separators=(',',':')).encode()).hexdigest(),
        'nonzero_reduced_rows':[[k,str(v)] for k,v in sorted(reduced.items())]
    }
    if a.include_seed:
        out['finite_seed_rows']=seeds
    a.output.write_text(json.dumps(out,indent=2)+'\n')
    print({k:v for k,v in out.items() if k not in ('nonzero_reduced_rows','finite_seed_rows')},out['nonzero_reduced_rows'][:2],flush=True)

if __name__=='__main__':
    main()
