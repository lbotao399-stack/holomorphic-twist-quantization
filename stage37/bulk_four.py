"""Ordinary and marked four-field bulk graphs at zero external momentum."""
from collections import Counter
from functools import lru_cache
from math import factorial
from pathlib import Path
import argparse
import gzip
import json
import sympy as s
from flint import fmpq
import polynomial_wick as w
from marked_bulk import cp, make_graph, sm, oi


def channels():
    a=("p1","p2","p3","p4")
    yield tuple((k,) for k in a)
    for i in range(4):
        b=a[i:]+a[:i]
        yield (b[:2],(b[2],),(b[3],))
    for i in range(2):
        b=a[i:]+a[:i]
        yield (b[:2],b[2:])


@lru_cache(None)
def moment(powers,n,cut,mark,pole):
    pairs=n-3+(mark is not None)+pole
    if sum(powers)!=2*pairs or any(k%2 for k in powers):
        return w.zero
    gaussian=s.sympify(s.prod(s.factorial2(k-1) for k in powers if k))/2**pairs
    free=tuple(int(i==mark) for i in range(n) if i!=cut)
    r,l=oi.F_param(1,free,pairs+2)
    if mark!=cut:
        v,l0=oi.F_param(0,free,pairs+2)
        assert l0==l
        r-=v
    else: assert not l  # R(epsilon) carries an explicit epsilon.
    factor=gaussian*r
    val=w.ctx.constant(fmpq(int(factor.p),int(factor.q)))
    if l:
        factor=-gaussian*l
        # Here tau0, tau1, tau2 encode the three different face logarithms.
        val+=fmpq(int(factor.p),int(factor.q))*w.variables[18+n-2]
    return val


def run(work,seg,which):
    work.mkdir(exist_ok=True,parents=True)
    keys=sm.ML.install(seg,sm.T,"bulk_four_")
    for index,groups in enumerate(channels()):
        if index not in which:continue
        path=work/f"quartic_{seg}_{index}.json.gz"
        if path.exists():continue
        pts={p:(0,0,0,0) for group in groups for p in group};n=len(groups)
        md,_,V,kernels=make_graph(groups,pts,keys)
        wick=w.PolynomialWick(md,{f"k{j}":v for j,v in kernels.items()},cp.Exact,cp.NP)
        seq=list(range(1,n))+[0]
        steps=[([(m,w.from_exact(v)) for m,v in V[j].items()],
                (f"k{j}","k0") if j==n-1 else (f"k{j}",)) for j in range(1,n)]
        rows={}
        logs=dict(zip(s.symbols("tau0 tau1 tau2"),(s.log(2),s.log(s.Rational(3,2)),s.log(s.Rational(4,3)))))
        @lru_cache(65536)
        def display(terms):
            return str(w.to_sym(w.ctx.from_dict(dict(terms))).xreplace(logs))
        for c in range(n):
            for m in [None,*range(n)]:
                choice={f"k{j}":"P" for j in range(n)};sign=1
                if c==m:choice[f"k{c}"]="R";sign=-1
                else:
                    choice[f"k{c}"]="K"
                    if m is not None:
                        choice[f"k{m}"]="Pp";sign=(-1)**(seq.index(m)<seq.index(c))
                rec=[]
                for mon,pol in wick.evaluate(V[0],steps,choice).items():
                    vals=[w.zero]*3
                    for k,cf in pol.terms():
                        for pole in range(3):
                            v=moment(k[:4],n,c,m,pole)
                            if v:vals[pole]+=w.ctx.term(sign*cf,(0,)*4+k[4:])*v
                    if any(vals):rec.append([md.describe(mon),*[display(tuple(v.terms())) for v in vals]])
                rows[f"{c}/{m}"]=rec
                print(seg,index,c,m,len(rec),flush=True)
        with gzip.open(str(path)+".tmp","wt") as fp:
            json.dump(dict(groups=groups,segment=seg,columns=["fields","finite","pole1","pole2"],values=rows),fp,separators=(",",":"))
        Path(str(path)+".tmp").replace(path)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("work",type=Path);p.add_argument("segment",type=int)
    p.add_argument("--graphs",nargs="+",type=int,default=list(range(7)))
    a=p.parse_args();run(a.work,a.segment,a.graphs)
