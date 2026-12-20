"""Two-loop hatted cuts, analytic Taylor moments and four-loop checks."""
from itertools import combinations,combinations_with_replacement
from functools import lru_cache

import sympy as s

K4=list(combinations(range(4),2))
L=s.symbols('l0:3')
t=s.symbols('t0:5')
a,b,r,h=s.symbols('a b r h')
lam=L+(-sum(L),)

def network(v,edges,t,l):
    n=len(edges)
    B=s.Matrix(v-1,n,lambda i,j:int(edges[j][0]==i)-int(edges[j][1]==i))
    td=s.diag(*t)
    C=s.Matrix.hstack(*B.nullspace())
    M=C.T*td*C
    U=M.det()
    R=C*M.adjugate()*C.T
    z=s.zeros(n,1)
    coords=B.row_join(s.Matrix(l)).rref()[0]
    for i,k in enumerate(B.rref()[1]): z[k]=coords[i,n]
    Y=(U*z-R*td*z).applyfunc(s.expand)
    assert (C.T*td*Y).applyfunc(s.expand).is_zero_matrix
    assert (B*Y-U*s.Matrix(l)).applyfunc(s.expand).is_zero_matrix
    assert s.expand(sum(t[i]*R[i,i] for i in range(n))-M.rows*U)==0
    return B,U,R,Y

def raw(B,R,Y):
    # Multiply each signed cut by U^(3n/2) to keep polynomial entries.
    v,n=B.shape
    @lru_cache(None)
    def vec(j,col):
        return s.Matrix([B[x//2,j] if x%2==col else 0 for x in range(2*v)])
    @lru_cache(None)
    def moment(J):
        if not J: return s.S.One
        if len(J)%2: return s.S.Zero
        return -sum(R[J[0],J[k]]*moment(J[1:k]+J[k+1:]) for k in range(1,len(J)))/2
    def cut(f):
        total=0
        for J in combinations([j for j in range(n) if j!=f],v-1):
            m=moment(J)
            if not m: continue
            cols=[vec(f,0),vec(f,1)]
            cols.extend(vec(k,int(k not in J)) for k in range(n) if k!=f)
            det=s.Matrix.hstack(*cols).det(method='domain-ge')
            if det:
                total+=det*m*s.prod(Y[k] for k in range(n) if k!=f and k not in J)
        return (-1)**f*total
    return [cut(j) for j in range(n)]

@lru_cache(None)
def central(missing,verify=False):
    edges=tuple(pair for pair in K4 if pair!=missing)
    k=next(i for i,e in enumerate(edges) if len(set(e+missing))==4)
    B,U,R,Y=network(4,edges,t,L)
    N=raw(B,R,Y)
    # No requested sign supplied to this step.
    w=s.cancel(N[k]/(t[k]*U**2))
    if verify:
        assert all(s.expand(N[f]-t[f]*U**2*w)==0 for f in range(5))
        assert s.expand(sum(N[f]*R[f,f] for f in range(5))-2*w*U**3)==0
        assert all(s.diff(U,t[f])==s.expand(R[f,f]) for f in range(5))
    subst={t[k]:1}
    for i,x,y in zip(missing,(a,b),(r,h)):
        j,l=[n for n,e in enumerate(edges) if i in e]
        subst[t[j]]=x*y
        subst[t[l]]=x*(1-y)
    assert s.expand(U.subs(subst))==a+b+a*b
    return w,edges,tuple(s.expand(z.subs(subst)) for z in Y)

@lru_cache(None)
def beta(j,k,m):
    # Powers j,k before the two Jacobian factors a b. Divide by pi.
    q=s.Rational(5,2)+m
    num=(q-j-2,q-k-2,j+k+4-q)
    assert min(num)>0
    ans=s.prod(s.gamma(i) for i in num)/s.gamma(q)/s.pi
    assert ans.is_Rational
    return ans

@lru_cache(None)
def moment(missing,word=()):
    w,edges,Y=central(missing)
    p=s.Poly(s.prod(Y[i] for i in word),a,b,r,h,*L)
    ans=0
    for (i,j,k,l,*powers),c in p.terms():
        ans+=c*beta(i,j,len(word))*s.prod(x**m for x,m in zip(L,powers))/((1+k)*(1+l))
    # Two-loop factor in units hbar^2/(16 pi^2), positive edge-current powers.
    return s.expand(-ans*w)

def four():
    for m in (2,3,4):
        v=m+2
        edges=tuple([(i,i+1) for i in range(m)]+[(i,m+1) for i in range(m+1)])
        times=tuple(range(1,2*m+2))
        B,U,R,Y=network(v,edges,times,tuple(range(1,m+2)))
        N=raw(B,R,Y)
        assert all(x==y*N[0] for x,y in zip(N,times))
        assert bool(N[0])==(m%2==0)
        assert sum(N[f]*R[f,f] for f in range(len(N)))==m*N[0]*U
        print('fan',m,'U',U,'weighted cut/U^(3n/2)',s.cancel(N[0]/U**s.Rational(3*m,2)))
    # Parallel lines and an unforced bivalent subdivision in a four-loop topology.
    edges=tuple([(i,i+1) for i in range(4)]+[(i,5) for i in range(5)])
    for e,word in [(edges,(0,2,3,4,5)),(edges[:-1]+(edges[-2],),(1,2,3,4,5))]:
        B,U,R,Y=network(6,e,tuple(range(1,10)),word)
        assert not any(raw(B,R,Y))
    print('four-loop parallel and zero-source bivalent controls: zero')

def check():
    count=0
    for p in K4:
        w,edges,Y=central(p,True)
        c=moment(p)
        i,j=p
        assert s.expand(c-(-1)**(K4.index(p)+1)*lam[i]*lam[j]/3)==0
        first=tuple(moment(p,(f,)) for f in range(5))
        # Every jet moment obeys vertex conservation and root conservation.
        for m in range(3):
            for W in combinations_with_replacement(range(5),m):
                for v in range(4):
                    lhs=sum((int(i==v)-int(j==v))*moment(p,tuple(sorted(W+(n,))))
                            for n,(i,j) in enumerate(edges))
                    assert s.expand(lhs-lam[v]*moment(p,W))==0
                    count+=1
        print('missing',p,'central',s.factor(w),'bare',s.factor(c),
              'first spoke',s.factor(first[edges.index(next(q for q in edges if 3 in q))]))
    assert moment((0,1),(3,))==s.expand(-L[0]*L[1]*(L[0]+6*L[1]+2*L[2])/30)
    print('all 30 individual hatted cuts, six Euler sums and',count,'moment identities passed')
    four()

if __name__=='__main__': check()
