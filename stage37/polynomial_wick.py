"""Exact polynomial arithmetic for momentum-dependent graded Wick contractions."""
from functools import lru_cache
from collections import defaultdict
from itertools import product
from flint import fmpq, fmpq_mpoly_ctx
import sympy as sp

names = 'q0 q1 q2 q3 b0 b1 b2 b3 c0 c1 c2 c3 g y ybar unused imag radical tau0 tau1 tau2 inverse log2 log3_2'.split()
ctx = fmpq_mpoly_ctx.get(names)
variables = ctx.gens()
zero = ctx.constant(0)
one = ctx.constant(1)
imag, radical = variables[16:18]
i_poly, r_poly = imag**2 + 1, radical**2 - 2

def reduce(poly):
    if not poly:return zero
    degrees = poly.degrees()
    if degrees[16] >= 2:poly = poly % i_poly
    if degrees[17] >= 2:poly = poly % r_poly
    return poly

def from_exact(x):
    d={}
    for root,part in enumerate((x.a,x.b)):
        for p,z in part.t.items():
            for im,val in enumerate((z.re,z.im)):
                if val:d[(*p,im,root,0,0,0,0,0,0)] = fmpq(val.numerator,val.denominator)
    return ctx.from_dict(d)

def to_sym(poly):
    syms = (*sp.symbols(' '.join(names[:16])),sp.I,sp.sqrt(2),*sp.symbols(' '.join(names[18:])))
    return sp.Add(*(sp.Rational(int(v.p),int(v.q))*sp.prod(s**int(n) for s,n in zip(syms,k) if n)
                    for k,v in poly.terms()))

class PolynomialWick:
    def __init__(self,md,kernels,exact,nf):
        self.md=md
        self.nf=nf
        self.modes={lab:{md.idx[lab],md.idx['-'+lab]} for lab in kernels}
        @lru_cache(None)
        def entry(lab,kind,a,b):
            v=kernels[lab][kind]({(a,b):exact.const(1)}).get(())
            return from_exact(v) if v else zero
        self.entry=entry
        @lru_cache(80000)
        def join(m,n,lines):
            product=md.S.mmul(m,n)
            if product is None:return
            sign,mono=product;terms=[]
            par=md.S.par
            for line in lines:
                i,j=[k for k,g in enumerate(mono) if g//nf in self.modes[line]]
                a,b=mono[i],mono[j]
                if (par[a]*sum(par[g] for g in mono[:i])+par[b]*(sum(par[g] for g in mono[:j])-par[a]))%2:sign=-sign
                terms.append((line,a,b))
                mono=mono[:i]+mono[i+1:j]+mono[j+1:]
            return sign,mono,terms
        self.join=join

    def evaluate(self,source,steps,choice):
        pool={m:from_exact(v) for m,v in source.items()}
        for terms,lines in steps:
            if not terms:return {}
            # A new vertex usually supplies exactly one endpoint of a cut
            # line. Index it by field species before taking the tensor product.
            # Wick signs are still evaluated on the full ordered monomials.
            modes=self.modes
            nf=self.nf
            def endpoints(mon,line):
                return tuple(i for i in mon if i//nf in modes[line])
            active = [
                line for line in lines
                if all(len(endpoints(monomial, line)) == 1 for monomial, _ in terms)
                and all(len(endpoints(monomial, line)) == 1 for monomial in pool)
            ]
            groups=defaultdict(list)
            species=[set() for _ in active]
            for n,weight in terms:
                ids=tuple(endpoints(n,line)[0] for line in active)
                groups[ids].append((n,weight))
                for i,v in enumerate(ids):species[i].add(v)
            @lru_cache(None)
            def candidates(ports):
                allowed=[]
                for line,a,options in zip(active,ports,species):
                    allowed.append([b for b in options if self.entry(line,choice[line],min(a,b),max(a,b))])
                return [row for ids in product(*allowed) for row in groups.get(ids,())]
            out={}
            for m,base in pool.items():
                ports=tuple(endpoints(m,line)[0] for line in active)
                for n,weight in candidates(ports):
                    j=self.join(m,n,lines)
                    if j is None:continue
                    sign,external,edges=j
                    v=weight
                    for line,a,b in edges:
                        factor=self.entry(line,choice[line],a,b)
                        if not factor:break
                        v=v*factor
                    else:out[external]=out.get(external,zero)+sign*base*v
            pool={m:x for m,v in out.items() if (x:=reduce(v))}
            candidates.cache_clear()
            if not pool:break
        return pool
