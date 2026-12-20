"""Finite sparse supercommutative jet algebra. No field equations imposed."""
from functools import lru_cache
from itertools import product
from fractions import Fraction

ODD={'c','T','s','pt','pr'}
def parity(x): return x[0] in ODD

def add(out,m,k):
    if k:
        coeff=out.get(m,0)+k
        if coeff: out[m]=coeff
        else: del out[m]

def sort_sign(M):
    seen=[]
    sign=1
    for x in M:
        if parity(x):
            for y in seen:
                if x==y: return 0
                if x<y: sign=-sign
            seen.append(x)
    return sign

def term(M,k=1):
    c=k*sort_sign(M)
    return P({tuple(sorted(M)):c}) if c else P()

class P(dict):
    def __neg__(self): return P({m:-c for m,c in self.items()})
    def __add__(self,X):
        if not isinstance(X,P): X=term((),X)
        out=P(self)
        for m,c in X.items(): add(out,m,c)
        return out
    __radd__=__add__
    def __sub__(self,X): return self+(-X)
    def __rsub__(self,X): return (-self)+X
    def __mul__(self,X):
        if not isinstance(X,P):
            return P({m:X*c for m,c in self.items()}) if X else P()
        out=P()
        for m,c in self.items():
            for n,d in X.items():
                k=c*d*sort_sign(m+n)
                if k: add(out,tuple(sorted(m+n)),k)
        return out
    __rmul__=__mul__
    def __truediv__(self,n): return self*Fraction(1,n)
    def deriv(self,D,odd=False):
        out=P()
        for m,c in self.items():
            for i,x in enumerate(m):
                for n,d in D(x).items():
                    t=m[:i]+n+m[i+1:]
                    k=c*d*sort_sign(t)
                    if k: add(out,tuple(sorted(t)),k)
                if odd and parity(x): c=-c
        return out
    def partial(self,x):
        return self.deriv(lambda y:term((),int(y==x)),parity(x))
    def D(self,j):
        return self.deriv(lambda y:P() if y[0] in ("K","W") else term((jet(y,j),)))

def jet(x,j):
    return x[:j+2]+(x[j+2]+1,)+x[j+3:]
def slot(s,i=0): return s,i,0,0,0
def X(s,i=0): return term((slot(s,i),))
def differentiate(table):
    @lru_cache(None)
    def apply(x):
        if x[:2] not in table: return P()
        ans=table[x[:2]]
        for j,k in enumerate(x[2:]):
            for _ in range(k): ans=ans.D(j)
        return ans
    return lambda poly:poly.deriv(apply,True)

class Quiver:
    """gl(n)+gl(m) in elementary matrices. k and W couplings are independent even tags."""
    def __init__(self,n,m):
        ranks=n,m
        self.ranks=ranks
        self.gauge=[(r,i,j) for r,h in enumerate(ranks) for i in range(h) for j in range(h)]
        self.g=range(len(self.gauge))
        self.matter=[(r,i,j) for r in range(4) for i in range(ranks[r//2]) for j in range(ranks[1-r//2])]
        self.f=range(len(self.matter))
        self.bracket=[]
        self.level=[]
        self.action=[]
        for A,(r,i,j) in enumerate(self.gauge):
            # t_A=-iT_A, so the trace form in t coordinates has a minus sign.
            self.level.append((A,self.gauge.index((r,j,i)),2*r-1))
            for B,(s,k,l) in enumerate(self.gauge):
                if r!=s: continue
                if j==k: self.bracket.append((A,B,self.gauge.index((r,i,l)),1))
                if l==i: self.bracket.append((A,B,self.gauge.index((r,k,j)),-1))
            for v,(s,k,l) in enumerate(self.matter):
                if r==s//2 and j==k: self.action.append((A,self.matter.index((s,i,l)),v,1))
                if r!=s//2 and i==l: self.action.append((A,self.matter.index((s,k,j)),v,-1))
        self.W=P()
        for i,j,k,l in product(range(n),range(m),range(n),range(m)):
            for b,d,sign in [(2,3,1),(3,2,-1)]:
                factors=((0,i,j),(b,j,k),(1,k,l),(d,l,i))
                self.W+=term(tuple(slot('p',self.matter.index(a)) for a in factors),sign)
        self.W=self.W*X('W')
    def table(self,wrong=0):
        z={(s,i):P() for s in ('c','ct','cr','T','B') for i in self.g}
        for i in self.g:
            z['ct',i]=X('c',i).D(0)
            z['cr',i]=X('c',i).D(1)
            z['T',i]=-X('cr',i).D(0)+X('ct',i).D(1)
        for i in self.f:
            z['p',i]=P()
            z['pt',i]=X('p',i).D(0)
            z['pr',i]=X('p',i).D(1)
            z['F',i]=-X('pr',i).D(0)+X('pt',i).D(1)
            z['s',i]=-self.W.partial(slot('p',i))
        for a,b,c,s in self.bracket:
            z['c',c]+=s*X('c',a)*X('c',b)/2
            for k in ('ct','cr','T'):
                z[k,c]+=s*X('c',a)*X(k,b)
            z['T',c]+=s*X('ct',a)*X('cr',b)
            z['B',a]+=s*X('c',b)*X('B',c)
        for a,b,k in self.level:
            z['B',a]+=k*X('K')*X('c',b).D(2)
        for a,i,j,s in self.action:
            for k in ('p','pt','pr','F'):
                z[k,i]+=s*X('c',a)*X(k,j)
            z['pt',i]-=s*X('ct',a)*X('p',j)
            z['pr',i]-=s*X('cr',a)*X('p',j)
            z['F',i]+=s*(X('ct',a)*X('pr',j)-X('cr',a)*X('pt',j)
                            +(1-2*(wrong==1))*X('T',a)*X('p',j))
            z['s',j]-=s*X('c',a)*X('s',i)
            z['B',a]-=(1-2*(wrong==2))*s*X('s',i)*X('p',j)
        return z
    def interaction(self):
        I=-self.W
        for a,b,c,s in self.bracket: I+=s*X('B',c)*X('c',a)*X('c',b)/2
        for a,i,j,s in self.action: I+=s*X('s',i)*X('c',a)*X('p',j)
        for a,b,k in self.level: I+=k*X('K')*X('c',a)*X('c',b).D(2)/2
        return I
