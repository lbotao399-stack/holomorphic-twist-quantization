"""Five- and six-field bulk residues, and the linear momentum jet of the four-field cut."""
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import argparse, gzip, json
import sympy as s
from flint import fmpq
import polynomial_wick as w
from bulk_degrees import HERE, BulkDegrees, compose, empty, families
from marked_bulk import cp, make_graph, oi, sm


def chain(md, vertices, kernels, sizes, choices, degrees, required, jet):
    # After the current vertex, the only open ends are -k0 and the next loop line.
    n = len(vertices)
    wick = w.PolynomialWick(md, {f"k{i}":v for i,v in kernels.items()}, cp.Exact, cp.NP)
    tail = degrees.prop[choices[0]]
    tails = [None]*n
    for j in range(n-1, -1, -1):
        tails[j] = tail
        tail = compose(degrees.step[choices[j], sizes[j]], tail)
    key = [("Pp" if k == "M" else k) for k in choices]
    @lru_cache(8192)
    def trim(terms, maximum):
        if maximum == empty:
            return w.zero
        terms = {p:cf for p,cf in terms
                 if sum(p[:8]) + int(maximum) >= required and sum(p[4:8]) <= jet}
        return w.reduce(w.ctx.from_dict(terms))
    def keep(mon, pol, j):
        modes = {g//cp.NP:g%cp.NP for g in mon}
        right = modes[md.idx[f"k{(j+1)%n}"]]
        left = modes[md.idx["-k0"]]
        return trim(tuple(pol.terms()), tails[j][right,left])
    pool = {m:p for m,v in vertices[0].items() if (p:=keep(m,w.from_exact(v),0))}
    for j in range(1,n):
        pairs = defaultdict(list)
        for mon,value in vertices[j].items():
            i = next(g for g in mon if g//cp.NP==md.idx[f"-k{j}"])
            pairs[i].append((mon,w.from_exact(value)))
        line=f"k{j}"
        @lru_cache(None)
        def matches(i):
            return [(mon,weight*prop) for k,opts in pairs.items()
                    if (prop:=wick.entry(line,key[j],min(i,k),max(i,k))) for mon,weight in opts]
        out=defaultdict(lambda:w.zero)
        for mon,base in pool.items():
            i=next(g for g in mon if g//cp.NP==md.idx[line])
            for other,weight in matches(i):
                joined=wick.join(mon,other,(line,))
                if joined is None:continue
                sign,result,_=joined
                value=keep(result,base*weight,j)
                if value:out[result]+=sign*value
        pool={m:p for m,v in out.items() if (p:=w.reduce(v))}
        matches.cache_clear()
        if not pool:break
    out=defaultdict(lambda:w.zero)
    for mon,v in pool.items():
        sign,m,((_,a,b),)=wick.join(mon,(),("k0",))
        prop=wick.entry("k0",key[0],a,b)
        if prop:out[m]+=sign*trim(tuple((v*prop).terms()),0)
    return {m:p for m,v in out.items() if (p:=w.reduce(v))}


@lru_cache(None)
def moment(powers,n,c,m,extra):
    # An extra time u_j/U comes from the linear Kirchhoff mean.
    r=n-3+int(m is not None)
    if 2*r!=sum(powers) or any(k%2 for k in powers):return w.zero
    gaussian=s.Integer(1)*s.prod(s.factorial2(k-1) for k in powers if k)/s.Integer(2)**r
    ex=[int(j==m and m!=c)+int(j==extra) for j in range(n)]
    free=tuple(e for j,e in enumerate(ex) if j!=c)
    mass=r+2+int(extra is not None)
    a,l=oi.F_param(1,free,mass)
    if c!=m and not ex[c]:
        b,k=oi.F_param(0,free,mass)
        assert l==k
        a-=b
    else:
        assert not l
    result=w.ctx.constant(fmpq(int((gaussian*a).p),int((gaussian*a).q)))
    if l:
        logcoef=-gaussian*l
        result+=fmpq(int(logcoef.p),int(logcoef.q))*w.variables[16+n]
    return result


def evaluate(work,seg,num,direction):
    degrees=BulkDegrees(seg)
    keys=sm.ML.install(seg,sm.T,'bulk_higher_')
    z=(0,)*4; p=tuple(cp.ring.BASE[4:8])
    legs=[f'p{i+1}' for i in range(num)]
    points=dict.fromkeys(legs,z)
    if direction:
        assert num==4 and 0<direction<num
        points[legs[direction-1]]=p;points[legs[-1]]=tuple(-x for x in p)
    work.mkdir(parents=True,exist_ok=True)
    for j,groups in enumerate(families(num)):
        path=work/f'ring_{seg}_{num}_{direction}_{j:02}.json.gz'
        if path.exists():continue
        sizes=tuple(map(len,groups));n=len(groups)
        marks = [None] if direction else [None, *range(n)]
        bounds = {(c,m):degrees.bound(sizes,c,m) for c in range(n) for m in marks}
        if any(d is not None and d >= int(bool(direction)) for d in bounds.values()):
            md,route,verts,kernels=make_graph(groups,points,keys)
            shifts=[int(v[0].coeff(p[0])) if hasattr(v[0],'coeff') else 0 for v in route]
        rows={};seq=list(range(1,n))+[0]
        @lru_cache(None)
        def integ(q,c,m):
            v=moment(q,n,c,m,None)
            if direction:
                for mu,power in enumerate(q):
                    if not power:continue
                    lower=q[:mu]+(power-1,)+q[mu+1:]
                    for e,shift in enumerate(shifts):
                        if shift:v+=power*shift*w.variables[4+mu]*moment(lower,n,c,m,e)
            return v
        @lru_cache(16384)
        def show(items):
            return str(w.to_sym(w.ctx.from_dict(dict(items))).subs(
                w.to_sym(w.variables[16+n]),s.log(s.Rational(n,n-1))))
        for c in range(n):
            for m in marks:
                d=bounds[c,m]
                values=[]
                if d is not None and d>=int(bool(direction)):
                    assert d<=1 if num==4 else d==0
                    choice=['R' if i==c==m else 'K' if i==c else 'M' if i==m else 'P' for i in range(n)]
                    sign=-1 if c==m else (-1)**(m is not None and seq.index(m)<seq.index(c))
                    for mon,raw in chain(md,verts,kernels,sizes,choice,degrees,2*(n-3+(m is not None)),int(bool(direction))).items():
                        total=w.zero
                        for k,cf in raw.terms():
                            if not (v:=integ(k[:4],c,m)):continue
                            total+=v*w.ctx.term(sign*cf,(0,)*4+k[4:])
                        if direction:
                            total=w.ctx.from_dict({k:v for k,v in total.terms() if sum(k[4:8])==1})
                        if total:values.append([md.describe(mon),show(tuple(total.terms()))])
                rows[f'{c}/{m}']=values
        rec=dict(segment=seg,legs=num,groups=groups,direction=direction,values=rows)
        with gzip.open(str(path)+'.tmp','wt') as out:json.dump(rec,out,separators=(',',':'))
        Path(str(path)+'.tmp').replace(path)
        print(seg,num,direction,j,len(rows),sum(map(len,rows.values())),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('work',type=Path);parser.add_argument('segment',type=int)
    parser.add_argument('legs',choices=(4,5,6),type=int);parser.add_argument('--direction',type=int,default=0)
    a=parser.parse_args();evaluate(a.work,a.segment,a.legs,a.direction)
