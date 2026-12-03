"""The complete curvature/scalar -> scalar/curvature exchange coefficient."""
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import gzip,json
import sympy as s

HERE=Path(__file__).resolve().parent


def read(name):
    with gzip.open(HERE/'data'/(name+'.jsonl.gz'),'rt') as source:
        yield from map(json.loads,source)


t,g=s.symbols('unused g')
z,h=s.symbols('z h',positive=True)
common=g**4*(t-1)**3


def compute():
    graphs={r['index']:r for r in read('two_site_zero_wick') if r['segment']==1}
    channels=defaultdict(dict)
    for i,r in graphs.items():
        for f1,f2,p1,p2,cut,mark,o1,o2,terms in r['moments']:
            if (f1,f2,o1,o2)!=('b','g','g','b'):continue
            channels[i][cut,mark]={tuple(a[:-1]):s.cancel(s.sympify(a[-1])/common) for a in terms}
    assert set(channels)=={1,21}
    first=channels[1]; route=graphs[1]['route']
    assert route[0]==route[2] and len(first)==8
    for m in ('L1','L3','L4','L5'):
        assert first['L0',m]=={k:-v for k,v in first['L2',m].items()}
    forests = {}
    for seg,idx,a,b,p,q,cut,mark,x,y,terms in read('two_site_forest_amplitudes'):
        if (seg,idx,a,b,x,y) == (1,1,'b','g','g','b'):
            forests[cut,mark] = {(tuple(inner),tuple(outer),kind,degree):s.sympify(value)
                                 for inner,outer,kind,degree,value in terms}
    assert first.keys()==forests.keys()
    for mark in ('L1','L3','L4','L5'):
        left,right=forests['L0',mark],forests['L2',mark]
        assert left.keys()==right.keys() and all(s.expand(left[k]+right[k])==0 for k in left)
    assert graphs[21]['route']==[[1,0],[-1,0],[0,1],[-1,-1],[0,1]]
    assert channels[21]=={(f'L{i}',f'L{i}'):{(1,0,0):16,(0,1,0):16} for i in (1,2,3,4)}
    # Let a=u0+u1, b=u2+u4, c=u3. Each surviving boundary cut gives 8b/U^3.
    # With a and c fixed, integrate the two parallel b-times by a second difference.
    b,T=s.symbols('b T',positive=True)
    antiderivative=-s.log(b+h)-h/(2*(b+h))
    assert s.cancel(s.diff(antiderivative,b,2)-b/(b+h)**3)==0
    double=antiderivative.subs(b,2*T)-2*antiderivative.subs(b,T+1)+antiderivative.subs(b,2)
    constant=-s.log(2)-s.log(2+h)-h/(2*(2+h))
    assert s.simplify(s.limit(double-s.log(T),T,s.oo)-constant)==0
    single=(4+h)/(2*(2+h)**2)
    assert s.simplify(s.integrate(b/(b+h)**3,(b,2,s.oo))-single)==0
    @lru_cache(None)
    def tail(f):
        prim=s.integrate(s.apart(f,h),h,risch=True)
        assert not prim.has(s.Integral)
        return s.expand_log(s.limit(prim,h,s.oo)-prim,force=True)
    k=z*(1-z)
    # u=a+c >= max(2/z,1/(1-z)), h=k*u. C has c=1 and h=z.
    A = k*(constant/h+tail(s.diff(constant,h)/h))
    B = z*tail(single/h)-2*k*tail(single/h**2)
    C = (3*z-2)*constant.subs(h,z)
    contributions={}
    def interval(f,a,b):
        primitive=s.integrate(s.expand_log(f,force=True),z,risch=True)
        assert not primitive.has(s.Integral),(f,primitive)
        # The logarithm of a positive rational factor may be returned as log(-x);
        # use endpoint limits on the same real interval before taking the real part.
        value=s.limit(primitive,z,b,dir='-')-s.limit(primitive,z,a,dir='+')
        return s.expand_log(s.re(value),force=True).expand()
    mid=s.Rational(2,3)
    for label,f in [('A',A),('B',B)]:
        value=0
        for left,right,h0 in ((0,mid,2*(1-z)),(mid,1,z)):
            expr=s.expand_log(f.subs(h,h0),force=True)
            value+=8*interval(expr,left,right)
        contributions[label]=s.expand_log(value,force=True).expand()
    contributions['C']=8*interval(C,mid,1)
    residueA=8*(s.integrate(z/2,(z,0,mid))+s.integrate(1-z,(z,mid,1)))
    residueC=8*s.integrate(3*z-2,(z,mid,1))
    assert residueA==residueC==s.Rational(4,3)
    raw=s.expand(contributions['A']+2*contributions['B']+contributions['C'])
    forest=next(r[-1] for r in read('two_site_finite_words') if r[:5]==[1,'b','g','g','b'])
    ell=s.Symbol('logLmu2')
    added=s.cancel(s.sympify(forest)/common)
    assert s.expand(added+8*(ell-2*s.log(2))/3)==0
    subtracted=s.expand(raw+(residueA+residueC)*ell+added)
    result=dict(remaining_graph=22,cuts=dict(L1='A',L2='B',L3='C',L4='B'),log_coefficients=['4/3','0','4/3','0'],
                bare_constants={k:str(v.expand()) for k,v in contributions.items()},subtracted_word=str(subtracted))
    (HERE/'two_site_exchange.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)


if __name__=='__main__':compute()
