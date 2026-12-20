"""Exact ranks of the relevant Koszul maps and the integrated HT degree test."""
from itertools import combinations, product
from fractions import Fraction

def compositions(n,k=4):
    if k==1:
        yield (n,)
    else:
        for j in range(n+1):
            for tail in compositions(n-j,k-1):
                yield (j,)+tail

def add(u,v):
    return tuple(i+j for i,j in zip(u,v))

def unit(i):
    return tuple(int(i==k) for k in range(4))

def vector_sum(vectors):
    w={}
    for fac,v in vectors:
        for i,x in v.items():
            w[i]=w.get(i,0)+fac*x
    return {i:v for i,v in w.items() if v}

def rank(cols):
    rows={}
    for v in cols:
        while v:
            k=min(v)
            if k not in rows:
                rows[k]={i:Fraction(x,v[k]) for i,x in v.items()}
                break
            v=vector_sum(((1,v),(-v[k],rows[k])))
    return len(rows)

# Strip only the nonzero row factors. Variable order x,y,u,v.
def D(a,m,drop=False):
    ds=(((0,2),), ((0,3),) if drop else ((0,3),(1,2)), ((1,3),))
    return {(a[:j]+a[j+1:],add(m,add(unit(r),unit(s)))):(-1)**j
            for j,i in enumerate(a) for r,s in ds[i]}

def matrix(p,d,drop=False):
    if d<0 or p<0: return {}
    return {(a,m):D(a,m,drop) for a in combinations(range(3),p) for m in compositions(d)}

def apply(A,u):
    return vector_sum((c,A[i]) for i,c in u.items())

def calc(drop=False):
    result=[]
    for p in range(4):
        d=4-p
        M=matrix(p,d,drop)
        B=matrix(p+1,d-2,drop)
        assert all(not apply(M,c) for c in B.values())
        r=rank(M.values())
        b=rank(B.values())
        h=len(M)-r-b
        result.append(h)
        if not drop:
            print('a degree',p,'spinors',d,'domain',len(M),'rank',r,'incoming',b,'H',h)
            if p==0:
                reps=[{k:1} for k in M if not sum(k[1][:2]) or not sum(k[1][2:])]
            if p==1:
                reps=[]
                for row in range(4):
                    i=(row//2)*2
                    v={((j,),add(unit(row),add(unit(k),unit(l)))):s
                       for j,(k,l,s) in enumerate(((i+1,i+1,1),(i,i+1,-1),(i,i,1)))}
                    reps.append(v)
            if p>=2: reps=[]
            assert len(reps)==h and all(not apply(M,u) for u in reps)
            assert rank([*B.values(),*reps])==b+h
            if reps:
                absR={abs(m[0]+m[1]-m[2]-m[3]) for v in reps for _,m in v}
                assert min(absR)>Fraction(d,2)+p
                print('  charge needed',min(absR),'available dimension',Fraction(d,2)+p)
    return result

assert calc()==[10,4,0,0]
bad=calc(True)
assert bad!=[10,4,0,0]
print('missing yu control',bad)

# c B phi psi w dz and two exterior slots. We count h = Delta + gh/2.
def allowed(g):
    out=[]
    for c,b,p,q,w,d in product(range(4),range(3),range(6),range(4),range(3),range(3)):
        for x,y in product(range(2),repeat=2):
            if 2*c+p+q+4*w-2*(x+y)!=2*g: continue
            if 4*b+p+3*q+4*d!=4*x: continue
            if c+2*b+p+2*q+2*w+2*d+x+y!=6+g: continue
            assert x==y==1
            out.append(' '.join(['c']*c+['B']*b+['phi']*p+['psi']*q+['w']*w+['dz']*d))
    return sorted(out)
for g,expect in [(0,('c c B','c c dz','c phi psi','B w','w dz','phi phi phi phi')),
                 (-1,('c B','c dz','phi psi'))]:
    got=allowed(g)
    print('integrated degree',g,got)
    assert got==sorted(expect)
