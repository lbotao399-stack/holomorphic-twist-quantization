"""First-page test in the reduced formal jet coordinates."""
from functools import lru_cache
from itertools import combinations,combinations_with_replacement
from fractions import Fraction as Rat
from jets import add,times,neg,d,prolong,letter,c,b,h,n,s,apply
from fans import linear
def scale(a,T):return {k:a*v for k,v in T.items() if a*v}
def prod(*rows):
    t={():1}
    for a in rows:t=times(t,a)
    return t
F=letter("F")
C=[letter("H",0,1),neg(letter("H",1,0))]
def hd(T):
    def one(v):
        x,i,j=v
        if x=="H":return prolong(neg(times(C[0],C[1])),i,j)
        if x=="F":return prolong(add(*(times(C[i],d(i,F)) for i in range(2))),i,j)
        assert x=="n" and i+j==0
        return prod(C[0],C[1],F)
    return apply(T,one,1)

@lru_cache(None)
def convert(name,i,j):
    if name in ("c1","c2"):return prolong(C[int(name[-1])-1],i,j)
    if name=="h":return {}
    if name=="b1":return scale(Rat(-j,i+j+1),letter("F",i,j-1)) if j else {}
    if name=="b2":return scale(Rat(i,i+j+1),letter("F",i-1,j)) if i else {}
    assert name=="n"
    if not i+j:return n
    lie=[add(*(add(times(c[k],d(k,v)),times(d(l,c[k]),b[k])) for k in range(2)))
         for l,v in enumerate(b)]
    terms=[]
    if i:terms.append(scale(Rat(i,i+j),prolong(lie[0],i-1,j)))
    if j:terms.append(scale(Rat(j,i+j),prolong(lie[1],i,j-1)))
    return neg(pull(add(*terms)))

def pull(T):
    return add(*(scale(a,prod(*(convert(*v) for v in m))) for m,a in T.items()))

def basis(k,g):
    # at L=1 on c c n (e^-h curl(e^-h b))^k. Dual count k, dimension 2k.
    for nn in range(min(1,k)+1):
        nc=g-nn
        nf=k-nn
        # H derivatives j have degree dimension j-2, F derivatives j have j+2
        total=2*k+2*nc-2*nf
        assert total==2*g
        Hs=[("H",l,r-l) for r in range(1,total+1) for l in range(r+1)]
        for hs in combinations(Hs,nc):
            j=sum(i+l for _,i,l in hs)
            if j>total:continue
            Fs=[("F",l,r-l) for r in range(total-j+1) for l in range(r+1)]
            for fs in combinations_with_replacement(Fs,nf):
                row=hs+fs+(("n",0,0),)*nn
                if any(sum(q[t] for q in row)!=g for t in (1,2)):continue
                yield tuple(sorted(row))
def eliminate(vec,rows):
    def subtract(v,t,c):
        return add(v,scale(-c,t))
    pivots={}
    for key in rows:
        v={key:Rat(1)}
        out=hd(v)
        while out:
            k=max(out)
            if k not in pivots:
                pivots[k]=(scale(1/out[k],out),scale(1/out[k],v))
                break
            u,t=pivots[k]
            v=subtract(v,t,out[k])
            out=subtract(out,u,out[k])
    prm={}
    for k in sorted(pivots,reverse=True):
        if k not in vec:continue
        u,t=pivots[k]
        prm=add(prm,scale(vec[k],t))
        vec=subtract(vec,u,vec[k])
    return vec,prm,len(pivots)

def lift(k):
    # Return the terms needed after pi s1. At most one h-jet can be used.
    curl=add(d(0,b[1]),neg(d(1,b[0])))
    extra=add(neg(times(d(0,h),b[1])),times(d(1,h),b[0]))
    w=prod(c[0],c[1],n,*([curl]*k))
    return add(w,scale(-2*k,times(h,w)),
               scale(k,prod(c[0],c[1],n,extra,*([curl]*(k-1)))))

def target(k):
    W=add(prod(letter("H",0,3),letter("H",3,0)),
          scale(-3,prod(letter("H",1,2),letter("H",2,1))))
    return prod(C[0],C[1],W,*([F]*k))

def check_chain():
    tests=0
    for r in range(6):
        for i in range(r+1):
            for name in ("c1","c2","b1","b2","h","n"):
                w=letter(name,i,r-i)
                assert pull(s(w))==hd(pull(w))
                tests+=1
    print("projection chain identities",tests)
    central=add(n,times(c[0],b[0]),times(c[1],b[1]))
    lifted=add(central,neg(times(h,central)))
    for w,a in ((central,Rat(-1,24)),(lifted,Rat(1,24))):
        q=pull(linear(1,w))
        assert prod(C[0],C[1],q)==scale(a,target(0))
        print("central ghost","raw" if w==central else "lifted",q)
    # The unrestricted primary at k=0 and its Chern-Simons correction.
    J=[[d(i,c[j]) for j in range(2)] for i in range(2)]
    tr=add(J[0][0],J[1][1])
    tr2=add(*(prod(J[i][j],s(J[j][i])) for i in range(2) for j in range(2)))
    tr3=add(*(prod(J[i][j],J[j][l],J[l][i]) for i in range(2) for j in range(2) for l in range(2)))
    cs=scale(Rat(1,16),add(scale(7,add(tr2,scale(Rat(-2,3),tr3))),times(tr,s(tr))))
    assert not s(lift(0))
    assert s(cs)==linear(1,lift(0)) and s(cs)
    for L in (1,2,3):
        assert not linear(L,cs)
        if L>1: assert not linear(L,lift(0))
    print("Chern-Simons primitive terms",len(cs),"one-loop terms",len(s(cs)))

if __name__=="__main__":
    check_chain()
    for k in range(9):
        z=pull(linear(1,lift(k)))
        assert not hd(z)
        basis0=list(basis(k,3))
        rem,prm,r=eliminate(z,basis0)
        assert add(rem,hd(prm))==z
        expect=scale(Rat(k-7,8),target(k)) if k else {}
        assert rem==expect
        print("power",k,"columns",len(basis0),"rank",r,
              "terms",len(z),"quotient coefficient",Rat(k-7,8) if k else "exact")
