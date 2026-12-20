"""Exact highest-spin integrals in the determinant frame.

G uses the Stage 26 scalar F1, F2. The Lorentz numerator is evaluated by
pairing plus with minus only. Counterterms use two *independent* normalized
simplices, including the shifted hatted numerator in the subintegral.
"""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Fr
from math import factorial, comb, prod
from itertools import product
from contractions import E, engine, COV

def add(d,k,v):
    if v:
        d[k]=d.get(k,0)+v
        if not d[k]:
            del d[k]

def mono_mul(A,B):
    out={}
    for x,c in A.items():
        for y,d in B.items():
            add(out,tuple(sorted(x+y)),c*d)
    return out

def poly_sum(*pairs):
    out={}
    for c,A in pairs:
        if c:
            for w,x in A.items():
                add(out,w,x*c)
    return out

def multiply(terms):
    res={():1}
    for p in terms:
        res=mono_mul(res,p)
        if not res:
            break
    return res

def den_data(lines,cls,mom):
    # Orient all a and c lines by +k and +l. b has no external shift.
    out=[]
    for i,(a,b) in enumerate(lines):
        u,v,x,y=mom[a]
        group=cls[i]
        s=u if u else v
        q=(s*u,s*v,s*x,s*y)
        assert q[:2]==((1,0),(1,-1),(0,1))[group]
        if group==1:
            assert q[2:]==(0,0)
        out.append((group,q))
    return tuple(out)

def powersum(A,B,n):
    return {(0,)*j+(1,)*(n-j):comb(n,j)*A**j*B**(n-j) for j in range(n+1)
            if (A or j==0) and (B or n==j)}

@lru_cache(20000)
def den_taylor(arcs,n):
    # Coefficient of k_-1^r k_-2^(n-r) with shift h in k+h.
    # h lies in the plus plane. -2 k.h = -k_-1 h2 + k_-2 h1.
    terms=[{():1}]+[{} for j in range(n)]
    for a,b in arcs:
        for j in range(n,0,-1):
            for r in range(1,j+1):
                for key,x in mono_mul(terms[j-r],powersum(-b,a,r)).items():
                    add(terms[j],key,x)
    return tuple((key.count(0),v) for key,v in terms[n].items())

def numerator(mon):
    factors=[]
    for d,(u,v,x,y) in mon:
        coeffs={(d,):u,(d+4,):v,():(x,y,0,0)[d]}
        factors.append({i:a for i,a in coeffs.items() if a})
    return multiply(factors)

@lru_cache(20000)
def match(a,c,b,d):
    # k_+^a l_+^c k_-^b l_-^d for one of the conjugate component pairs.
    if a+c!=b+d:
        return ()
    return tuple(((j,a+b-2*j,c-b+j),factorial(a)*factorial(c)*comb(b,j)*comb(d,a-j))
                 for j in range(max(0,a-d),min(a,b)+1))

@lru_cache(20000)
def wick(ke):
    # Covariance entries carry their +/-2. The scalar routine includes 1/2 per pair.
    m=match(ke[0],ke[4],ke[3],ke[7])
    n=match(ke[1],ke[5],ke[2],ke[6])
    c=(-2)**(ke[0]+ke[4])*2**(ke[1]+ke[5])
    out={}
    for x,a in m:
        for y,b in n:
            add(out,tuple(i+j for i,j in zip(x,y)),a*b*c)
    return tuple(out.items())

def scalar(den,pairs):
    if den[2]:
        return engine.int2(sum(pairs),den,*pairs)
    assert pairs[1:]==(0,0) and den[1]==0
    return engine.int1(pairs[0],den[0],0)

@lru_cache(16000)
def full(den,mon,hk,nt):
    # Only the unique Taylor bidegrees capable of completing the Wick pairs.
    counts=tuple(sum(j==g for j,q in den) for g in range(3))
    shifts=[tuple(sorted(q[2:] for j,q in den if j==g)) for g in (0,2)]
    reduced=Counter()
    for w,fac in numerator(mon).items():
        ke=[w.count(j) for j in range(8)]
        t0=ke[1]+ke[5]-ke[2]-ke[6]
        t1=ke[0]+ke[4]-ke[3]-ke[7]
        if min(t0,t1)<0:
            continue
        for a in range(t0+t1+1):
            c=t0+t1-a
            da=(counts[0]+a,counts[1],counts[2]+c)
            for i,x in den_taylor(shifts[0],a):
                for j,y in den_taylor(shifts[1],c):
                    if i+j!=t0:
                        continue
                    v=ke.copy()
                    v[2]+=i
                    v[3]+=a-i
                    v[6]+=j
                    v[7]+=c-j
                    for bk,mult in wick(tuple(v)):
                        pk=tuple(x+y for x,y in zip(hk,bk))
                        reduced[da,pk]+=fac*x*y*mult
    out=Counter()
    for (da,pk),fac in reduced.items():
        if not fac:
            continue
        mp,ser=scalar(da,pk)
        if ser is None:
            continue
        assert mp==0
        ser=E.eps_pow(nt,ser)
        assert ser.top>=0
        for j,d in ser.c.items():
            if j<=0:
                for s,x in d.items():
                    add(out,(j,*s),fac*x)
    return tuple(sorted(out.items()))

@lru_cache(10000)
def beta(w,m,n):
    r=sum(i<m for i in w)
    return Fr(prod(factorial(j) for j in Counter(w).values()),
              factorial(m+r-1)*factorial(n+len(w)-r-1))

def integrate(poly,m,n):
    return sum((v*beta(w,m,n) for w,v in poly.items()),Fr(0))

def counter_hats(hs,il,iv,inside):
    # The two hat-momentum nodes are paired either on the inner or outer integral.
    # In the latter case their coefficients include the shift of the inner mean.
    hh=hs['K']
    assert len(hh) in (0,2)
    w=[(hh[0][0],hh[1][0],not inside)] if hh else []
    def is_in(x):
        own=hs['owner'].get(x)
        return own is not None and own[1] in (iv if own[0]=='v' else il)
    counts=E.hat_value2(hs["words"],hs["label_edges"],w,is_in)
    ni=sum(links<=il for links in hs["empty"])
    no=len(hs["empty"])-ni
    return tuple((a+ni,b+no,v*hs['sign']) for (a,b),v in counts.items() if v)

def norm(v):
    s=next(x for x in v[:2] if x)
    assert abs(s)==1
    return tuple(s*j for j in v)

def subdata(den,sub,inside):
    def rotate(q):
        return norm((*sub(*q[:2]),*q[2:]))
    inner=tuple(sorted((rotate(q),int(j!=1)) for j,q in den if j in inside))
    outer=tuple(sorted(rotate(q) for j,q in den if j not in inside))
    return inner,outer

ONE={():1}
@lru_cache(15000)
def ct_moments(inner,outer,mon,hat,inside):
    """Return coefficients by outer Wick count and extra powers of d-4.

    Inner quadratic divergence, when present, includes the full d-dimensional
    variance in the mass-shift polynomial. No cut-dependent scalar fit.
    """
    m,n=len(inner),len(outer)
    if m>3:
        return ()
    assert all(q[0]==1 for q,_ in inner) and all(p[:2]==(0,1) for p in outer)
    assert m>=2 and n>=2,(m,n)
    def form(entries):
        return {(i,):v for i,v in entries if v}
    S=form((i,q[1]) for i,(q,mass) in enumerate(inner))
    V=[form((i,q[j+2]) for i,(q,mass) in enumerate(inner)) for j in range(2)]
    Q=[form((i+m,-q[j+2]) for i,q in enumerate(outer)) for j in range(2)]
    def outer_factor(p):
        return poly_sum((p[1],ONE),(-p[0],S))
    def mean(d,p):
        return poly_sum((p[d+2],ONE),(-p[0],V[d]),(1,mono_mul(outer_factor(p),Q[d])))
    plus=[(d,p) for d,p in mon if d<2]
    minus=[(d,p) for d,p in mon if d>=2]
    assert len(hat)+2*len(minus)==2*(m+n-4)
    means=[mean(d,p) for d,p in plus]
    # count, Wick coefficient, remaining plus factors, removed index
    options=[]
    if hat:
        C=( {():hat[0][0]*hat[1][0]} if inside else
            mono_mul(outer_factor(hat[0]),outer_factor(hat[1])) )
        options.append((int(inside),C,means,None))
    elif minus:
        a,p=minus[0]
        for j,(b,q) in enumerate(plus):
            if a+b==3:
                c=int(COV[a,b].real)
                C=({():p[0]*q[0]*c} if inside else
                   poly_sum((c,mono_mul(outer_factor(p),outer_factor(q)))))
                options.append((int(inside),C,means[:j]+means[j+1:],j))
    else:
        assert not inside
        options=[(0,ONE,means,None)]
    out=Counter()
    for Pin,C,rem,cut in options:
        if not C or 2+Pin<m:
            continue
        powers=2+Pin-m
        Pout=m+n-4-Pin
        # log residues: one factor of 1/2 for *each* inner or outer pair
        common=poly_sum((Fr(1,2**(Pin+Pout)),C))
        if powers==0:
            out[Pout,0]+=integrate(multiply([common,*rem]),m,n)
            continue
        assert powers==1 and Pin==1 and Pout==0
        # Gamma(-1+eps) residue = -1. Delta = m^2 M + R q^2 + 2 q.r.
        M=form((i,mass) for i,(q,mass) in enumerate(inner))
        R=poly_sum((1,form((i,q[1]**2) for i,(q,mass) in enumerate(inner))),(-1,mono_mul(S,S)))
        mass=integrate(multiply([common,M,*rem]),m,n)
        out[0,0]-=mass
        var=integrate(multiply([common,R,*rem]),m,n)
        out[1,0]-=2*var
        out[1,1]-=var/2
        # q=Q+fluctuation. The derivative of 2 q.(r+RQ) contracts with one plus slot.
        for i,j in enumerate(j for j in range(len(plus)) if j!=cut):
            d,q=plus[j]
            r=poly_sum((1,form((l,v[1]*v[2+d]) for l,(v,massflag) in enumerate(inner))),
                       (-1,mono_mul(S,V[d])),(1,mono_mul(R,Q[d])))
            out[1,0]-=integrate(multiply([common,outer_factor(q),r,*rem[:i],*rem[i+1:]]),m,n)
    return tuple((p,k,x) for (p,k),x in out.items() if x)

@lru_cache(3000)
def ct_laurent(n,P,ni,no,special):
    # Inner residue only. If the only internal hat factor supplies a finite
    # lower cut, that finite local coefficient must also be removed.
    if ni>=2 or (ni==1 and not special):
        return ()
    outer=E.SE.gamma_ser(n-2-P,1)*E.SE.mpow_ser(-1,2)
    t=E.eps_pow(ni+no,outer).shift(-1)
    assert t.top>=0
    return tuple(((k,*s),-v) for k,c in t.c.items() if k<=0 for s,v in c.items() if v)

def forests(lines,ts,mon,den,hs,cls,kind):
    for name,sub,subset in E.scheme_maps(kind):
        if subset is None:
            for hk,d in engine.hat_pairs(hs,'G',sub,None,None).items():
                for (ni,no),x in d.items():
                    if x:
                        yield 'G',ni,no,x,full(tuple(sorted(den)),mon,hk,ni+no)
            continue
        il={i for i in cls if cls[i] in subset}
        iv={v for i in il for v,k in lines[i]}
        special=E._special(ts,iv)
        inner,outer=subdata(den,sub,subset)
        if len(inner)>3:
            continue
        def rot(p):
            return (*sub(*p[:2]),*p[2:])
        hh=tuple(rot(v) for k,v,_ in hs['K'])
        pol=tuple(sorted((d,rot(p)) for d,p in mon))
        for inside in (False,True):
            if inside and (len(den)<5):
                continue
            if not inside and len(inner)>2:
                continue
            table=counter_hats(hs,il,iv,inside)
            if not table:
                continue
            for P,k,v in ct_moments(inner,outer,pol,hh,inside):
                for ni,no,x in table:
                    if x:
                        yield ('finite' if ni else 'pole'),ni,no+k,x*v,ct_laurent(len(outer),P,ni,no+k,special)
