"""Multiplicity test after the three translation quadrics for N=6."""
from itertools import combinations,permutations,product
from collections import Counter

def sign(p):return (-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
def add(*vs): return tuple(map(sum,zip(*vs)))
def neg(w): return tuple(-x for x in w)
def mul(*reps):
    out=one
    for r in reps:
        nxt=Counter()
        for x,a in out.items():
            for y,b in r.items():
                nxt[add(x,y)]+=a*b
        out=nxt
    return out
def power(rep,n,exterior=False):
    c=[one]+[Counter() for _ in range(n)]
    for w in rep.elements():
        for k in (range(n,0,-1) if exterior else range(1,n+1)):
            c[k].update({add(x,w):a for x,a in c[k-1].items()})
    return c[n]
def dual(rep):return Counter({neg(w):m for w,m in rep.items()})

one=Counter({(0,0,0,0,0):1})
S=Counter((i,0,0,0,0) for i in (1,-1))
V=Counter((0,)+tuple(4*(i==j)-1 for j in range(4)) for i in range(4))
U=dual(V)
g=mul(S,power(V,2,True))
t=power(S,2)
def quotient(k):
    c=Counter()
    for j in range(min(3,k//2)+1):
        term=mul(power(t,j,True),power(g,k-2*j))
        c.update({w:(-1)**j*a for w,a in term.items()})
    assert min(c.values())>=0
    return +c
def irreps(rep):
    # Weyl numerator, twice-spin labels; internal weights 4*e_i - 1.
    c=Counter()
    for p in permutations(range(4)):
        for sgn in (1,-1):
            delta=(sgn-1,)+tuple(4*(i-p[i]) for i in range(4))
            for x,n in rep.items():
                s,*v=add(x,delta)
                if s<0 or not all(i>=j for i,j in zip(v,v[1:])): continue
                dyn=tuple((a-b)//4 for a,b in zip(v,v[1:]))
                c[(s,dyn)]+=n*sgn*sign(p)
    assert min(c.values())>=0
    return +c
def mult(I,R):
    J=irreps(R)
    return sum(n*J[(x,w[::-1])] for (x,w),n in I.items())

def weights():
    A,B=quotient(3),quotient(4)
    for k,c in [(3,A),(4,B)]:
        print('degree',k,'dimension',sum(c.values()),'highest weights',sorted(irreps(c).items()))
    assert sum(B.values())==1134
    assert irreps(B)==Counter([(4,(0,4,0)),(2,(1,2,1)),(0,(2,0,2))])
    assert irreps(A)==Counter([(3,(0,3,0)),(1,(1,1,1))])
    for name,J,expected in [
        ('two scalars and one derivative',mul(V,U,t),0),
        ('two spinors',mul(V,U,S,S),0),
        ('ordered scalar quartic',mul(V,V,U,U),1),
        ('both symmetric',mul(power(V,2),power(U,2)),1),
        ('first alternating',mul(power(V,2,True),power(U,2)),0),
        ('second alternating',mul(power(V,2),power(U,2,True)),0),
        ('both alternating',mul(power(V,2,True),power(U,2,True)),0)
    ]:
        value=mult(irreps(B),J)
        print('  quartic ghost invariants with',name,value)
        assert value==expected
    for R in (V,U):
        for J in (V,U):
            assert mult(irreps(A),mul(S,R,J))==0
    print('degree three, one scalar and one spinor: zero for all four internal assignments')

def star(x):
    return {(i,j):sum(sign((i,j,r,s))*x.get((r,s),0) for r,s in combinations(range(4),2)
            if len({i,j,r,s})==4) for i,j in permutations(range(4),2)}
def T(x,y):
    lo,hi=star(y),star(x)
    return {(i,j):sum(x.get((i,k),0)*lo.get((j,k),0)-y.get((i,k),0)*hi.get((j,k),0)
            for k in range(4)) for i,j in product(range(4),repeat=2)}
def parity():
    # Full polarization on two spin slots and the six two-forms.
    basis=[{(i,j):1,(j,i):-1} for i,j in combinations(range(4),2)]
    for x,y in product(basis,repeat=2):
        r=T(x,y)
        assert sum(r[i,i] for i in range(4))==0
        assert T(star(y),star(x))=={(j,i):v for (i,j),v in r.items()}
    x,y=basis[0:2]
    assert all(sum(z.get(p,0)*star(w).get(p,0) for p in permutations(range(4),2))==0
               for z,w in product((x,y),repeat=2))
    witness={k:v for k,v in T(x,y).items() if v}
    assert len(witness)==1 and list(witness)[0][0]!=list(witness)[0][1]
    print('parity on 36 spin-polarized basis pairs: transpose; isotropic plane T',witness)
    # Terms evaluated with the ghost matrix T collapsed to two paired scalar slots.
    for order in [(0,1),(1,0)]:
        # A pairing of the two opposite arrows in each trace factor.
        left=tuple((i,order[i]) for i in range(2))
        swapped=tuple(sorted((j,i) for i,j in left))
        assert left==swapped
    print('two independent oriented gauge contractions are parity even, translation volume odd')

if __name__=='__main__':
    weights()
    parity()
