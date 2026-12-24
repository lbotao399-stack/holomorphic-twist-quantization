"""Sparse sequential graded Wick contraction of ordered vertex monomials."""
from functools import lru_cache
import sympy as sp

class Wick:
    def __init__(self, md, kernels, exact, nf):
        self.md = md
        self.nf = nf
        self.modes = {lab: {md.idx[lab], md.idx["-"+lab]} for lab in kernels}
        @lru_cache(None)
        def coefficient(lab, kind, a, b):
            entry = kernels[lab][kind]({(a,b):exact.const(1)}).get(())
            return entry.sym() if entry else 0
        self.coefficient = coefficient

    def evaluate(self, source, steps, choice):
        par = self.md.S.par
        pool = {m:c.sym() for m,c in source.items()}
        for vertices,lines in steps:
            new={}
            for m,v in pool.items():
                for n,w in vertices:
                    prod=self.md.S.mmul(m,n)
                    if prod is None:
                        continue
                    sign,merged=prod
                    weights=[]
                    for line in lines:
                        i,j=[k for k,g in enumerate(merged) if g//self.nf in self.modes[line]]
                        a,b=merged[i],merged[j]
                        factor=self.coefficient(line,choice[line],a,b)
                        if not factor:
                            break
                        if (par[a]*sum(par[g] for g in merged[:i])+
                            par[b]*(sum(par[g] for g in merged[:j])-par[a]))%2:
                            sign=-sign
                        weights.append(factor)
                        merged=merged[:i]+merged[i+1:j]+merged[j+1:]
                    else:
                        new.setdefault(merged,[]).append(sign*v*w*sp.prod(weights))
            pool={m:sp.expand(sp.Add(*v)) for m,v in new.items()}
            pool={m:c for m,c in pool.items() if c!=0}
            if not pool: break
        return pool
