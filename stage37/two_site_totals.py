"""Sum the two-site graph amplitudes coefficient by coefficient in the heat-window sectors."""
from collections import Counter,defaultdict
from functools import lru_cache
from fractions import Fraction
from pathlib import Path
import argparse,gzip,json
import sympy as s
from flint import fmpq
import polynomial_wick as w
from two_site_schwinger import HERE

def run(prefix):
    def load(suffix):
        with gzip.open(HERE/'data'/f'{prefix}_{suffix}.jsonl.gz','rt') as f:return list(map(json.loads,f))
    masters=load('mellin_masters');amps=load('mellin_amplitudes')
    variables=s.symbols('c0 g y ybar unused')
    @lru_cache(None)
    def poly(t):
        p=s.Poly(s.sympify(t),*variables)
        out={}
        for exp,coeff in p.terms():
            for ir,part in enumerate(coeff.as_real_imag()):
                for root in (0,1):
                    v=part.coeff(s.sqrt(2),root) if root else part.subs(s.sqrt(2),0)
                    if v:
                        key=[0]*len(w.names)
                        for i,d in zip((8,12,13,14,15),exp):key[i]=d
                        key[16:18]=ir,root
                        out[tuple(key)]=fmpq(int(v.p),int(v.q))
        return w.ctx.from_dict(out)
    # Keep the local letter representative used by q1_density_analyze.hol_class.
    compressed=defaultdict(lambda:defaultdict(lambda:w.zero))
    for seg,idx,a,b,x,y,c,m,f,h,row in amps:
        col=compressed[seg,a,b,f,h]
        for j,coef in row:
            col[j]+=poly(coef)*fmpq(1,3**((f=='be')+(h=='be')))
    @lru_cache(None)
    def sym(pol):return str(w.to_sym(w.ctx.from_dict(dict(pol))))
    @lru_cache(None)
    def rational(t):
        q=Fraction(t);return fmpq(q.numerator,q.denominator)
    @lru_cache(None)
    def stored(t):return str(w.to_sym(w.ctx.from_dict(dict(t))))
    target=HERE/'data'/f'{prefix}_word_sums.jsonl.gz'
    census={}
    with gzip.GzipFile(filename=str(target),mode='wb',mtime=0) as out:
        for word,coeffs in sorted(compressed.items()):
            totals=defaultdict(lambda:w.zero)
            for j,pol in coeffs.items():
                if pol:
                    for i,rat in masters[j][-1]:totals[i]+=rational(rat)*pol
            vals=[[i,stored(tuple(v.terms()))] for i,v in sorted(totals.items()) if v]
            out.write((json.dumps([*word,vals],separators=(',',':'))+'\n').encode())
            census[' '.join(map(str,word))]=len(vals)
    print('nonzero output channels',sum(bool(v) for v in census.values()),'linear combination lengths',census,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--prefix',default='two_site');run(p.parse_args().prefix)
