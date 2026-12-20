"""Compare the component Ward engine to the N=4 superfield formula of LLC.
Reference ec86fe6, main.tex lines 4112-4123 and 5011-5037.
Use g=1, SU(2); no gauge projection. Input species, jets and colours open.
The superfield engine uses no slot Hessian, potential attachments or
component functional derivative from the component engine.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product, combinations
from math import factorial, comb
from pathlib import Path
import sys

from sympy import I, Rational
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"stage42"/"eft"))
from charge import Charge
from period import fan_moment


colours=range(3)
C={(i,j,k):(j-i)*(k-i)*(k-j)//2 for i,j,k in permutations(colours)}
rho={(a,j+3*t,i+3*t):-v for (j,a,i),v in C.items() for t in colours}
W={(i,j+3,k+6):I*v for (i,j,k),v in C.items()}
u=Charge(C,rho,W)


def component(n,word):
    return {m:(-1)**sum(x[0] in ('b','c') for x in m+word)*v
            for m,v in u.act(n,word).items()}


# (kind, flavour) -> (ordered theta tuple, coefficient)
fields={('c',0):((),I),('b',0):((0,1,2),-I)}
diff={('c',0):((0,1,2),-I),('b',0):((),-I)}
for j in colours:
    cycle=((j+1)%3,(j+2)%3)
    fields['gamma',j]=(j,),1
    fields['beta',j]=cycle,-1
    diff['gamma',j]=cycle,-1
    diff['beta',j]=(j,),-1


def odd(x):
    return x[0] in ('c','beta')


def name(x,d,p,q):
    return x[0],3*x[1]+d,p,q


def exterior(t):
    if sorted(t)!=[0,1,2]:
        return 0
    return (-1)**sum(i>j for i,j in combinations(t,2))


@lru_cache(maxsize=8192)
def colour(indices):
    # Multiply the actual Levi-Civita matrices in path order.
    chain={(i,i):1 for i in colours}
    for a in indices:
        chain={(i,k):v*C[a,j,k] for (i,j),v in chain.items()
               for k in colours if (a,j,k) in C}
    return chain


@lru_cache(maxsize=8192)
def moment(jets):
    # Independent polar expansion of the two ordered simplex measures.
    n=len(jets)-1
    result=defaultdict(F)
    for splits in product(*(product(range(p+1),range(q+1)) for p,q in jets)):
        powers=[]
        a=b=c=d=0
        coeff=1
        for (p,q),(j,k) in zip(jets,splits):
            powers.append((j+k,p+q-j-k))
            a+=j; b+=k; c+=p-j; d+=q-k
            coeff*=comb(p,j)*comb(q,k)
        w=coeff*fan_moment(powers)
        for r in range(n+1):
            result[a+n-r,b+r,c+r,d+n-r]+=(-1)**r*comb(n,r)*w
    return {m:v for m,v in result.items() if v}


@lru_cache(maxsize=4096)
def berezin(seq):
    t=()
    pref=1
    for x in seq:
        y,z=diff[x]
        t+=y
        pref*=z
    if len(set(t))<len(t):
        return ()
    rows=[]
    for a,(i,v) in fields.items():
        for b,(j,w) in fields.items():
            sign=exterior(i+j+t)*(-1)**(odd(a)*len(j)+(odd(a)+odd(b))*len(t))
            if sign:
                rows.append((a,b,pref*sign*v*w))
    return tuple(rows)


def superfield(n,word):
    pairs=berezin(tuple((x[0],x[1]//3) for x in word))
    rows=defaultdict(int)
    if not pairs:
        return {}
    for ordered in permutations(word):
        indices=tuple(x[1]%3 for x in ordered)
        jets=tuple(x[2:] for x in ordered)
        for (u1,u2),k in colour(indices).items():
            for (a,b,c,d),w in moment(jets).items():
                for x,y,m in pairs:
                    l=name(x,u1,a,b)
                    r=name(y,u2,c,d)
                    if l==r and odd(l):
                        continue
                    sign=-1 if odd(l) and odd(r) and l>r else 1
                    rows[tuple(sorted((l,r)))]+=sign*k*w*m
    return {m:v*(-1)**n*I**(n+1)/2 for m,v in rows.items() if v}


def check(word):
    n=len(word)-1
    a=component(n,word)
    b=superfield(n,word)
    assert a==b,(word,a,b)
    return len(a)


def main():
    for n in range(1,5):
        tested=matched=entries=0
        for seq in product(fields,repeat=n+1):
            # Keep all ordered species through n=2. At n>=3 inspect all
            # Berezin-admissible ordered species and a null control below.
            if n>=3 and not berezin(seq):
                continue
            selected=[(0,)*(n+1),tuple(j%3 for j in range(n+1))]
            for idx in selected[:1+(n<=3)]:
                word=tuple(name(x,i,0,0) for x,i in zip(seq,idx))
                k=check(word)
                tested+=1
                matched+=bool(k)
                entries+=k
        assert matched and check(tuple(('c',j%3,j,0) for j in range(n+1)))==0
        print("Q",n,"open rows",tested,"nonzero",matched,"entries",entries)
    for n in range(1,5):
        # n+1 simultaneous derivatives with different colour and jet data.
        tests=entries=0
        for seq in ( [('b',0)]*n+[('c',0)],
                     [('gamma',0),('beta',0)]+[('b',0)]*(n-1),
                     [('beta',0),('beta',1)]+[('b',0)]*(n-1)):
            idx=(0,)*(n+1)
            word=tuple(name(x,i,int(j%2==0),j%2) for j,(x,i) in enumerate(zip(seq,idx)))
            entries+=check(word)
            tests+=1
        assert entries
        print("Q",n,"mixed-jet rows",tests,"entries",entries)
    print("All component and superspace rows equal with the b,c sign change.")


if __name__=='__main__':
    main()
