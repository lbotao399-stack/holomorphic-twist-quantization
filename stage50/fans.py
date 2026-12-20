"""Physical-normalization fan rows. At order L multiply by (16 pi^2 M_Pl^2)^(-L).
Input ('b1',j,k) means j,k unscaled holomorphic derivatives. No complex fits.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path
import sys
import jets

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"stage42"/"eft"))
from period import fan_moment

opposite={"c1":"b1","c2":"b2","h":"n"}
opposite.update({y:x for x,y in opposite.items()})
def jet(x,*slots):return (x,slots.count(0),slots.count(1))
def c(i):return "c"+str(i+1)
def b(i):return "b"+str(i+1)
def vertices():
    for i,j in product(range(2),repeat=2):
        yield 0,-1,(jet(c(i)),jet(c(j),i),jet(b(j)))
        for r,t in ((0,1),(1,0)):
            sign=(-1)**r
            yield 1,F(7*sign,16),(jet("h"),jet(c(j),r,i),jet(c(i),t,j))
            yield 1,F(sign,16),(jet("h"),jet(c(i),r,i),jet(c(j),t,j))
    for i in range(2):
        yield 0,1,(jet(c(i)),jet("h",i),jet("n"))

@lru_cache(None)
def permutations_of_vertex(X,initial,level):
    # slot labels 0: spoke, 1: left end, 2: right end.
    total=defaultdict(F)
    for L,w,slots in vertices():
        if L!=level:continue
        for order in permutations(range(3)):
            s,a,z=[slots[k] for k in order]
            if s[0]!=opposite[X]:continue
            # component choices on the three slots are 12,0,0 on first
            # vertex and 1,2,0 on all others.
            masks=[(3 if initial else 1,0 if initial else 2,0)[order.index(i)]
                   for i in range(3)]
            par=[(int(jets.odd(x))+A.bit_count())%2 for x,A in zip(slots,masks)]
            power=sum(par[i]*masks[j].bit_count()+int(masks[i]==2 and masks[j]==1)
                      for i,j in combinations(range(3),2))
            power+=sum(par[i]*par[j] for i,j in combinations(order,2) if i>j)
            total[s,a,z]+=(-1)**power*w
    return tuple((s,a,z,w) for (s,a,z),w in total.items() if w)

@lru_cache(None)
def paths(names,levels):
    if len(names)==1:
        return tuple((((s,a,z),),w) for s,a,z,w in permutations_of_vertex(names[0],True,levels[0]))
    rows=[]
    for path,t in paths(names[:-1],levels[:-1]):
        for s,a,z,w in permutations_of_vertex(names[-1],False,levels[-1]):
            if opposite[a[0]]==path[-1][2][0]:
                rows.append((path+((s,a,z),),t*w))
    return tuple(rows)

def koszul(order,par):
    return (-1)**sum(par[i]*par[j] for i,j in combinations(order,2) if i>j)

def wick(xs,path):
    m=len(xs)
    par=[int(jets.odd(v)) for v in xs]
    for i,(s,a,z) in enumerate(path):
        par.extend((int(jets.odd(v))+int(i!=0 and t!=2))%2
                   for t,v in enumerate((s,a,z)))
    order=[0,m]
    # Missing contact is separated from its scalar integral. Its physical
    # contact is -1. Every oriented ordinary line starts at a zero form.
    sign=(-1)**(m+1)*(-1)
    for i in range(1,m):
        q=m+3*i
        order.extend([i,q,q-1,q+1])
        sign*=(-1)**(par[i]+par[q-1])
    order.extend([m+1,4*m-1])
    assert sorted(order)==list(range(4*m))
    return sign*koszul(order,par)

@lru_cache(maxsize=16384)
def moments(a):
    return fan_moment(tuple(zip(a[0::2],a[1::2])))

def mult(terms,linear):
    row=defaultdict(int)
    for (a,p),C in terms.items():
        for idx,j,w in linear:
            if not w:continue
            u=a if idx is None else a[:idx]+(a[idx]+1,)+a[idx+1:]
            v=p[:j]+(p[j]+1,)+p[j+1:]
            row[u,v]+=w*C
    return {k:c for k,c in row.items() if c}

@lru_cache(maxsize=8192)
def integrate(spokes,rails):
    # q_i=alpha_i p + beta_i q. Rail l (1..m-1) = -p + sum_{i<l} q_i.
    m=len(spokes)
    terms={((0,)*(2*m),(0,0,0,0)):1}
    for i,(a,b0) in enumerate(spokes):
        for s,n in enumerate((a,b0)):
            for _ in range(n):terms=mult(terms,[(2*i,s,1),(2*i+1,s+2,1)])
    for i,(a,b0) in enumerate(rails,1):
        for s,n in enumerate((a,b0)):
            if not n:continue
            # choose the shorter expansion, using total alpha=total beta=1
            if i<=m//2:
                polys=[(None,s,-1)]+[(j,s+2*(j%2),1) for j in range(2*i)]
            else:
                polys=[(None,s+2,1)]+[(j,s+2*(j%2),-1) for j in range(2*i,2*m)]
            for _ in range(n):terms=mult(terms,polys)
    out=defaultdict(F)
    for (a,p),v in terms.items():out[p]+=v*moments(a)
    for i in range(m-1):
        tmp=defaultdict(F)
        for (a,b0,c0,d),w in out.items():
            tmp[a+1,b0,c0,d+1]+=w
            tmp[a,b0+1,c0+1,d]-=w
        out=tmp
    return tuple((p,v) for p,v in out.items() if v)

def sumjet(x,y):
    return x[1]+y[1],x[2]+y[2]

@lru_cache(maxsize=2048)
def ordered(xs,counterterm):
    m=len(xs)
    out=defaultdict(F)
    for pos in (range(m) if counterterm else (-1,)):
        for path,v in paths(tuple(x[0] for x in xs),tuple(int(i==pos) for i in range(m))):
            sp=tuple(sumjet(x,row[0]) for x,row in zip(xs,path))
            ra=tuple(sumjet(path[i-1][2],path[i][1]) for i in range(1,m))
            sign=(-1)**(sum(sum(row[0][1:]) for row in path)+sum(
                         sum(row[1][1:]) for row in path[1:]))
            v*=sign*wick(xs,path)
            p,q=path[0][1],path[-1][2]
            for (a,b0,c0,d),w in integrate(sp,ra):
                U=(p[0],p[1]+a,p[2]+b0)
                V=(q[0],q[1]+c0,q[2]+d)
                out[U,V]+=v*w
    return {k:v for k,v in out.items() if v}

def put(out,v,w):
    odds=[x for x in v if jets.odd(x)]
    if len(odds)!=len(set(odds)):return
    k=tuple(sorted(v))
    out[k]+=(-1)**sum(i>j for i,j in combinations(odds,2))*w

@lru_cache(maxsize=2048)
def act(L,word,component=None):
    if L==0:
        return jets.s({word:1})
    out=defaultdict(F)
    labels=range(len(word))
    for ct in (0,1):
        if component is not None and ct!=component:continue
        m=L+1-ct
        for pick in permutations(labels,m):
            rest=tuple(i for i in labels if i not in pick)
            sign=koszul(pick+rest,[jets.odd(x) for x in word])
            tail=tuple(word[i] for i in rest)
            for ends,v in ordered(tuple(word[i] for i in pick),ct).items():
                put(out,ends+tail,v*sign/2)
    return {k:v for k,v in out.items() if v}

def linear(L,poly,component=None):
    out=defaultdict(F)
    for w,c0 in poly.items():
        for t,v in act(L,w,component).items():out[t]+=c0*v
    return {k:v for k,v in out.items() if v}
def square(L,word):
    return jets.add(*(linear(i,act(L-i,word)) for i in range(L+1)))
