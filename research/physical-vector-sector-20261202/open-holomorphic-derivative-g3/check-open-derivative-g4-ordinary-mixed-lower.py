#!/usr/bin/env python3
"""Exact lower mixed-source reductions and independent repeated-line cuts."""
import argparse, hashlib, json
from collections import Counter, defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import product
from math import comb, prod
from multiprocessing import Pool
from pathlib import Path
import sympy as S

H=Path(__file__).resolve().parent
def load(name):return SourceFileLoader(name,str(H/(name+".py"))).load_module()
C=load("check-open-derivative-g4-ordinary-vector-lower")
P=load("replay-open-derivative-g4-ordinary-mixed-lower")
F,G=C.F,C.G
R=load("check-open-derivative-g4-ordinary-vector-lower-reversal")
ZERO=S.S.Zero

def assemble(path):
    polynomials=defaultdict(lambda:defaultdict(lambda:ZERO))
    local=defaultdict(lambda:[ZERO,ZERO])
    words=defaultdict(lambda:[defaultdict(lambda:defaultdict(lambda:ZERO)),
                              defaultdict(lambda:[ZERO,ZERO]),0,0])
    rows=json.loads(path.read_text())
    reversed_count=R.do([(4,ch,i,w.split("/")[0],"raw",n,rs)
                         for ch,i,w,mode,n,rs in rows if mode=="barred" and w.endswith("/partial")])
    reversed_count+=R.do([(4,ch,i,w.split("/")[0],"raw",n,rs)
                          for ch,i,w,mode,n,rs in rows if mode=="barred" and w.endswith("/connection")])
    for ch,i,w,mode,n,rs in rows:
        raw,uv,_,_=words[ch,i,w]
        words[ch,i,w][2+(mode=="hat")]+=n
        for r,*extra in rs:
            key=C.canonical(r)
            if mode=="hat":
                for k,z in enumerate(extra):uv[key][k]+=S.sympify(z)
            else:
                for e,h,t,z in extra[0]:raw[key][tuple(e),h,t]+=S.sympify(z)
    checks=ranks=0
    counts=[]
    for (ch,i,w),(raw,uv,m,n) in sorted(words.items()):
        for r in raw.keys()|uv.keys():
            p,h=C.local(r,raw[r])
            assert [p,h]==list(map(S.expand,uv[r])),(ch,i,w,r,p,h,uv[r])
            checks+=1
            doubled=next(v for v,k in Counter(r).items() if k==2)
            hat_soft=sum(z*prod((-x)**a for x,a in zip(doubled,e))
                         for (e,hr,tag),z in raw[r].items() if hr==0 and tag==1)
            assert S.expand(hat_soft)==0,(ch,i,w,r,hat_soft)
            grades={sum(e)+h for (e,h,t),z in raw[r].items() if z}
            assert all(v<=2*len(r)-5 for v in grades),(ch,i,w,r,grades)
            ranks=max(ranks,*grades) if grades else ranks
            for (e,hr,t),z in raw[r].items():
                if t==0:
                    assert hr==0
                    polynomials[ch,i,r][e]+=z
            local[ch,i,r][0]+=p
            local[ch,i,r][1]+=h
        counts.append([ch,i,w,m,n])
    data={k:tuple((e,str(z)) for e,z in sorted(v.items()) if z)
          for k,v in polynomials.items() if any(v.values())}
    for k in local.keys()-data.keys():assert not any(local[k]),(k,local[k])
    return data,local,counts,checks,ranks,reversed_count

def triple_cut(routes,terms):
    distinct=list(dict.fromkeys(routes))
    assert len(distinct)==3 and len(routes)==4 and distinct[0]==(0,0,0,0)
    repeated=distinct.index(next(v for v,n in Counter(routes).items() if n==2))
    m=S.Matrix.hstack(*(S.Matrix(r) for r in distinct[1:]))
    affine=m*(m.T*m).inv()
    p=-affine*S.Matrix([r.dot(r)/2 for r in (m[:,0],m[:,1])])
    dp=affine*S.Matrix([S.Rational(int(j==repeated)-int(repeated==0),2) for j in (1,2)])
    t=S.eye(4)-affine*m.T
    rad=-p.dot(p)
    drad=int(repeated==0)-2*p.dot(dp)
    @lru_cache(None)
    def wick(idx):
        if not idx:return S.S.One
        first,*tail=idx
        return sum(t[first,j]*wick(tuple(tail[:i]+tail[i+1:])) for i,j in enumerate(tail))
    result=ZERO
    for e,z in terms:
        z=S.sympify(z)
        for ns in product(*(range(k+1) for k in e)):
            rank=sum(ns)
            if rank%2:continue
            ids=tuple(i for i,k in enumerate(ns) for _ in range(k))
            w=wick(ids)/prod(range(2,rank+1,2))
            if not w:continue
            v=[p[i]**(k-n) for i,(k,n) in enumerate(zip(e,ns))]
            dv=sum((k-n)*dp[i]*p[i]**(k-n-1)*prod(v[:i]+v[i+1:])
                   for i,(k,n) in enumerate(zip(e,ns)) if n<k)
            j=rank//2
            radial=j*rad**(j-1)*drad*prod(v) if j else ZERO
            result+=z*w*prod(comb(k,n) for k,n in zip(e,ns))*(rad**j*dv+radial)
    return S.expand(result)

def integrate(item):
    (ch,i,r),num=item
    distinct=tuple(dict.fromkeys(r))
    assert len(distinct) in (3,4) and len(r)==len(distinct)+1,r
    so=next(v for v,k in Counter(r).items() if k==2)
    assert S.expand(sum(S.sympify(z)*prod((-x)**n for x,n in zip(so,e)) for e,z in num))==0,(ch,i,r)
    p,f=F.reduce(r,num)
    assert f.coeff(F.LOG)==p
    master=F.scalar_symbol(distinct)
    top=G.cut(r,num) if len(distinct)==4 else triple_cut(r,num)
    assert S.expand(f.coeff(master)-top)==0,(ch,i,r,master,f.coeff(master),top)
    return [ch,i,r,str(p),str(f),str(master),str(top)]

def main():
    a=argparse.ArgumentParser()
    a.add_argument("raw",type=Path)
    a.add_argument("dest",type=Path)
    a.add_argument("--workers",type=int,default=8)
    b=a.parse_args()
    data,local,counts,checks,ranks,reversed_count=assemble(b.raw)
    print("Verified local packets:",checks,"routes:",len(data),"maximum numerator rank:",ranks,flush=True)
    checksum=hashlib.sha256(b.raw.read_bytes()).hexdigest()
    journal=b.dest.with_suffix(".routes.jsonl")
    got={}
    if journal.exists():
        for l in journal.read_text().splitlines():
            s,row=json.loads(l)
            k=row[0],row[1],tuple(map(tuple,row[2]))
            assert s==checksum and k in data and k not in got
            got[k]=row
    work=[(k,num) for k,num in sorted(data.items()) if k not in got]
    if work:
        with Pool(b.workers) as pool,journal.open("a",buffering=1) as fh:
            for row in pool.imap_unordered(integrate,work):
                ch,i,r,*_=row
                got[ch,i,tuple(r)]=row
                fh.write(json.dumps([checksum,row])+"\n")
    sums=defaultdict(lambda:[ZERO,ZERO,ZERO])
    for k,row in sorted(got.items()):
        ch,i,r=k
        p,f=map(S.sympify,row[3:5])
        ep,h=local[k]
        assert p==ep,(k,p,ep)
        for j,x in enumerate((p,f,h)):sums[ch,i][j]+=x
    clean=[[ch,i,*map(str,map(S.expand,row))] for (ch,i),row in sorted(sums.items())]
    dest={"raw_sha256":checksum,"word_route_local_checks":checks,"orientation_reversals":reversed_count,"max_rank":ranks,"counts":counts,
          "differentiated_cut_checks":dict(sorted(Counter(len(set(k[2])) for k in got).items())),
          "sums":clean,"routes":[v for _,v in sorted(got.items())]}
    b.dest.write_text(json.dumps(dest,indent=1)+"\n")
    for ch,i,p,f,h in clean:
        print(ch,i,p,h,len(S.sympify(f).free_symbols),flush=True)

if __name__=="__main__":main()
