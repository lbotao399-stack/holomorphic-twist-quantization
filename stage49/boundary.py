"""PBW current sectors for psl(2|2) after shifting q, exact sparse rational ranks."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from sympy import eye
from ads import unit,columns,flat,bracket,s_tr

def differential():
    # Supertraceless matrices in the order 0,1 even and 2,3 odd.
    b=[unit(4,i,j) for i,j in product(range(4),repeat=2) if i!=j]
    par=[int((i<2)^(j<2)) for i,j in product(range(4),repeat=2) if i!=j]
    b+=[unit(4,0,0)-unit(4,1,1),unit(4,2,2)-unit(4,3,3)]
    par+=[0,0]
    q=unit(4,0,2)
    B=columns(b+[eye(4)],4)
    L=(B.T*B).inv()*B.T
    rows=[]
    for x,j in zip(b,par):
        d=flat(bracket(q,x,1,j))
        assert B*L*d==d
        rows.append({i:F(c) for i,c in enumerate((L*d)[:-1,0]) if c})
    # The q action descends at every level, including the double pole.
    for i,j in product(range(14),repeat=2):
        assert s_tr(bracket(q,b[i],1,par[i])*b[j]+(-1)**par[i]*b[i]*bracket(q,b[j],1,par[j]),2)==0
    return par,rows

par,D=differential()
def monomials(level,start=0):
    if level==0:
        yield ()
        return
    for t in range(start,level*14):
        r,i=divmod(t,14)
        for tail in monomials(level-r-1,t+par[i]):
            yield (t,)+tail

def act(word):
    out=defaultdict(F)
    prefix=0
    for j,t in enumerate(word):
        k,i=divmod(t,14)
        for a,u in D[i].items():
            b=14*k+a
            if par[a] and b in word:continue
            s=prefix
            if par[a]:
                s+=sum(par[l%14] for l in word[:j] if l>b)
                s+=sum(par[l%14] for l in word[j+1:] if l<b)
            target=tuple(sorted(word[:j]+(b,)+word[j+1:]))
            out[target]+=(-1)**s*u
        prefix+=par[i]
    return {k:v for k,v in out.items() if v}

def rank(level):
    words=list(monomials(level))
    maps={w:act(w) for w in words}
    pivots={}
    for w in words:
        a=maps[w].copy()
        b=defaultdict(F)
        for u,c in a.items():
            for v,d in maps[u].items():b[v]+=c*d
        assert not any(b.values())
        while a:
            p=max(a)
            c=a[p]
            if p not in pivots:
                pivots[p]={u:v/c for u,v in a.items()}
                break
            for u,v in pivots[p].items():
                f=a.get(u,0)-c*v
                if f:a[u]=f
                elif u in a:del a[u]
    return len(words),len(pivots)

def main():
    n=4
    expected=[1]+[0]*n
    for r in range(1,n+1):
        for _ in range(2):
            for j in range(n,r-1,-1):
                expected[j]+=expected[j-r]
    print("mode weight | PBW dimension | rank | cohomology | two odd currents")
    for j in range(n+1):
        size,r=rank(j)
        print(j,size,r,size-2*r,expected[j])
        assert size-2*r==expected[j]
if __name__=="__main__":main()
