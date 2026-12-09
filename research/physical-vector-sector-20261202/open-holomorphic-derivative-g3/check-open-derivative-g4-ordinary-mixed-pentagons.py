#!/usr/bin/env python3
"""Reduce doubled ordinary Ward cycles, calibrating the physical sewing at g^3."""
import argparse
import json
from collections import defaultdict, Counter
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from multiprocessing import Pool
from math import prod
from pathlib import Path
import sympy as S

H = Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name, str(H / (name + ".py"))).load_module()
F = load("bmhv-five-route-master-probe")
G = load("check-bb-g3-ordinary-box-cut")
ZERO = S.Integer(0)

def assemble(path):
    polynomials = defaultdict(lambda: defaultdict(lambda: ZERO))
    local = defaultdict(lambda: [ZERO,ZERO])
    counts = Counter()
    for ch, slot, word, mode, sites, routes in json.loads(path.read_text()):
        counts[ch, slot, mode] += sites
        for r, *items in routes:
            # Sorting reorders the product of commuting denominators, not Wick slots.
            key = ch, slot, tuple(sorted(map(tuple, r), key=lambda a: (any(a),a)))
            if mode == "hat":
                for i,x in enumerate(items): local[key][i] += S.sympify(x)
            else:
                for e,v in items[0]: polynomials[key][tuple(e)] += S.sympify(v)
    return {k:tuple((e,str(z)) for e,z in sorted(v.items()) if z) for k,v in polynomials.items()
            if any(v.values())},local,counts

def validate_g3(data, reference):
    new = defaultdict(lambda: defaultdict(lambda: ZERO))
    for (channel,_,r),terms in data.items():
        assert len(set(r))==4
        key = str(F.scalar_symbol(tuple(dict.fromkeys(r))))
        new[key][channel] += G.cut(r,terms)
    ref = json.loads(reference.read_text())["masters"]
    assert new.keys() == ref.keys()
    for key, v in new.items():
        for ch in ("vector-antifield", "antighost"):
            assert S.expand(v[ch] - S.sympify(ref[key]["rows"][ch])) == 0, (key,ch,v[ch])
            print("Validated g^3 master:",key,ch,str(S.expand(v[ch])),flush=True)

@lru_cache(None)
def five_cut_aux(r):
    counts=Counter(r)
    u=tuple(counts)
    assert len(u)==5 and list(counts.values()).count(2)==1
    i=tuple(counts.values()).index(2)
    shifts=[S.Matrix(x)-S.Matrix(u[0]) for x in u[1:]]
    A=S.Matrix.hstack(*shifts)
    assert A.det()
    inv=A.T.inv()/2
    # Solve all four differences of inverse propagators for the barred loop vector.
    base=inv*S.Matrix([-v.dot(v) for v in shifts])
    slope=inv*S.Matrix([int(j==i)-int(i==0) for j in range(1,5)])
    radial=-base.dot(base)
    radial_prime=int(i==0)-2*base.dot(slope)
    y=S.Matrix(5,5,lambda i,j:F.sq(u[i],u[j]))
    weights=y.inv()*S.ones(5,1)
    return base-S.Matrix(u[0]),slope,radial_prime/radial,tuple(zip([F.scalar_symbol(F.omit(u,i)) for i in range(5)],weights))

def reduced_five_cut(r,terms):
    x,dx,ratio,box = five_cut_aux(r)
    value=ZERO
    for e,v in terms:
        p=[a**n for a,n in zip(x,e)]
        d=sum(n*dx[i]*x[i]**(n-1)*prod(p[:i]+p[i+1:])
              for i,n in enumerate(e) if n)
        value+=S.sympify(v)*(d-ratio*prod(p))
    return S.expand(value*sum(k*v for k,v in box))

def reduce_one(item):
    k,num=item
    c,slot,r=k
    check=reduced_five_cut(r,num)
    # The doubled massless scalar by itself has a soft pole. The actual
    # tensor numerator must suppress this before comparing UV residues.
    doubled=next(a for a,n in Counter(r).items() if n==2)
    assert sum(S.sympify(z)*prod((-a)**p for a,p in zip(doubled,e))
               for e,z in num)==0, (k,"doubled-line soft limit")
    # On a rank-four set of routes there is no barred transverse tensor.
    # Substitute the exact affine loop solution directly into the numerator.
    powers=tuple(Counter(r).values())
    kept=tuple(dict.fromkeys(r))
    ds,origin,mu,T,_=F.setup(kept)
    assert T==S.zeros(4)
    zero=S.Poly(0,*ds,domain=S.QQ_I)
    linear=[S.Poly(v,*ds,domain=S.QQ_I) for v in mu-origin]
    tables=[[x**p for p in range(max(e[i] for e,z in num)+1)] for i,x in enumerate(linear)]
    pol=zero
    for e,z in num:
        pol+=(tables[0][e[0]]*tables[1][e[1]]*tables[2][e[2]]*tables[3][e[3]]).mul_ground(S.sympify(z))
    p,f=map(S.expand,F.reduce_polys(kept,powers,(pol,zero)))
    assert S.expand(f.coeff(F.LOG)-p)==0
    # Exclude pinches from the pentagon-derived part of the box coefficients.
    constant=S.sympify(pol.coeff_monomial((0,)*5))
    i=powers.index(2)
    linear_i=S.sympify(pol.coeff_monomial(tuple(int(j==i) for j in range(5))))
    y=S.Matrix(5,5,lambda i,j:F.sq(kept[i],kept[j]))
    beta=y.inv()*S.ones(5,1)
    cut_from_reduction=(linear_i+2*beta[i]*constant)*F.scalar(kept,(1,)*5)[1]
    assert S.expand(cut_from_reduction-check)==0, (k,cut_from_reduction,check)
    return [c,slot,r,str(p),str(f),str(check)]

def main():
    a=argparse.ArgumentParser()
    a.add_argument("raw",type=Path)
    a.add_argument("dest",type=Path)
    a.add_argument("--reference",type=Path)
    a.add_argument("--workers",type=int,default=6)
    a.add_argument("--local-only",action="store_true")
    args=a.parse_args()
    data,local,counts=assemble(args.raw)
    if args.reference:
        validate_g3(data,args.reference)
        return
    assert data
    metadata={"counts":[[*k,v] for k,v in sorted(counts.items())],
              "local":[[*k,*map(str,v)] for k,v in sorted(local.items())],
              "ncoeff":[[*k,len(v)] for k,v in sorted(data.items())]}
    if args.local_only:
        angular=load("replay-open-derivative-g4-ordinary-vector-pentagons")
        receipt=defaultdict(lambda:[0,0,ZERO,ZERO])
        for (ch,j,r),num in sorted(data.items()):
            k=ch,j,r
            lead=2*len(r)-4
            h=next(a for a,n in Counter(r).items() if n==2)
            assert sum(S.sympify(z)*prod((-x)**n for x,n in zip(h,e)) for e,z in num)==0
            t=tuple(map(sum,zip(*r)))
            raw=ZERO
            for e,z in num:
                v=S.sympify(z)
                if sum(e)==lead:
                    raw+=v*angular.angular(e)
                elif sum(e)==lead+1:
                    raw-=2*v*sum(q*angular.angular(angular.increment(e,i)) for i,q in enumerate(t))
                else:
                    assert sum(e)<lead
            pole,hat=local[k]
            assert S.expand(raw-pole)==0
            row=receipt[ch,j]
            for i,x in enumerate((1,len(num),pole,hat)):row[i]+=x
        for k,(p,h) in local.items():
            if k not in data:assert p==0 and h==0
        metadata["local_sums"]=[[*k,r,n,str(p),str(h)] for k,(r,n,p,h) in sorted(receipt.items())]
        args.dest.write_text(json.dumps(metadata,indent=1)+"\n")
        print(metadata["local_sums"],flush=True)
        return
    journal=args.dest.with_suffix(".routes.jsonl")
    records={}
    if journal.exists():
        for line in journal.read_text().splitlines():
            row=json.loads(line)
            records[row[0],row[1],tuple(map(tuple,row[2]))]=row
    remain=[(k,v) for k,v in sorted(data.items()) if k not in records]
    if remain:
        with Pool(args.workers) as pool,journal.open("a",buffering=1) as fh:
            for row in pool.imap_unordered(reduce_one,remain):
                fh.write(json.dumps(row)+"\n")
                ch,j,r,p,f,check=row
                records[ch,j,tuple(map(tuple,r))]=row
                print(ch,j,r,"pole",p,flush=True)
    sums=defaultdict(lambda:[ZERO,ZERO,ZERO,ZERO])
    for k,(ch,j,r,p,f,check) in sorted(records.items()):
        pole=S.sympify(p)
        expected,hat=local[k]
        assert S.expand(pole-expected)==0,(k,pole,expected)
        for i,z in enumerate((pole,S.sympify(f),hat,S.sympify(check))):
            sums[ch,j][i]+=z
    sa=[(ch,j,*[str(S.expand(z)) for z in v]) for (ch,j),v in sorted(sums.items())]
    metadata["sums"]=sa
    metadata["routes"]=[r for _,r in sorted(records.items())]
    args.dest.write_text(json.dumps(metadata,indent=1)+"\n")
    for x in sa:
        row,sym=S.sympify(x[3]),S.sympify(x[-1])
        print(x[:3], x[4],"finite boxes",sum(str(z).startswith("box_") for z in row.free_symbols),
              "triangles",sum(str(z).startswith("triangle_") for z in row.free_symbols),flush=True)

if __name__=="__main__":
    main()
