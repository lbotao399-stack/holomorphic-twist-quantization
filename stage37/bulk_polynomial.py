"""Symbolic one-loop bulk cuts; coefficientwise Schwinger integration over Q(i,sqrt(2))."""
from collections import Counter,defaultdict
from functools import lru_cache
from math import comb,factorial,prod
from pathlib import Path
import argparse,json
import sympy as s
from flint import fmpq
import polynomial_wick as w
from marked_bulk import cp,oi,sm,make_graph

def shift_vectors(groups):
    b,c=w.variables[4:8],w.variables[8:12]
    zero=(w.zero,)*4
    points={'p1':b,'p2':c,'p3':tuple(-i-j for i,j in zip(b,c))}
    out=[];vec=zero
    for group in groups:
        out.append(vec)
        vec=tuple(x+sum((points[k][mu] for k in group),w.zero) for mu,x in enumerate(vec))
    return out

def integral(groups):
    route=shift_vectors(groups);n=len(route);T=w.variables[18:18+n];u=w.variables[21]
    beta=[sum((T[j]*v[mu] for j,v in enumerate(route)),w.zero) for mu in range(4)]
    gamma=sum((T[j]*sum(x*x for x in v) for j,v in enumerate(route)),w.zero)
    exponent=u*sum(x*x for x in beta)-gamma
    @lru_cache(None)
    def moments(alpha,shift):
        by_pairs={0:w.one}
        for mu,a in enumerate(alpha):
            if not a:continue
            terms={}
            for pairs in range(a//2+1):
                k=a-2*pairs
                cf=fmpq(factorial(a),factorial(k)*factorial(pairs)*4**pairs)
                terms[pairs]=cf*u**(a-pairs)*beta[mu]**k
            new=defaultdict(lambda:w.zero)
            for j,poly in by_pairs.items():
                for i,v in terms.items():new[j+i]+=poly*v
            by_pairs=new
        return u*u*sum((v*exponent**(j+shift)/factorial(j+shift) for j,v in by_pairs.items() if j+shift>=0),w.zero)
    @lru_cache(None)
    def face(pows,c,mark):
        e,m=list(pows[:n]),int(pows[3]); is_boundary=mark==c
        if mark is not None and mark!=c:e[mark]+=1
        free=tuple(int(a) for i,a in enumerate(e) if i!=c)
        def value(x):
            rat,log=oi.F_param(x,free,m)
            return fmpq(int(rat.p),int(rat.q)), fmpq(int(log.p),int(log.q))
        r,l=value(1)
        if not is_boundary and not e[c]:
            r0,l0=value(0); assert l==l0
            return w.ctx.constant(r-r0)-l*w.variables[20+n] if l else w.ctx.constant(r-r0)
        assert not l
        return w.ctx.constant(r)
    @lru_cache(None)
    def integrate(alpha,c,mark,pole):
        pol=moments(alpha,3-n-int(mark is not None)-pole)
        result=w.zero
        for k,cf in pol.terms():
            base=k[:18]+(0,0,0,0)+k[22:]
            result+=w.ctx.term(cf,base)*face(k[18:22],c,mark)
        return result
    return integrate

def run(work,seg,selection):
    syms=tuple(cp.ring.BASE);b=syms[4:8];c=syms[8:12]
    pts={'p1':b,'p2':c,'p3':tuple(-x-y for x,y in zip(b,c))}
    channels=[(('p1',),('p2',),('p3',)),(('p1','p2'),('p3',)),(('p2','p3'),('p1',)),(('p3','p1'),('p2',))]
    keys=sm.ML.install(seg,sm.T,'bulk_poly_')
    for i,groups in enumerate(channels):
        if i not in selection:continue
        out=work/'bulk-polynomial';out.mkdir(exist_ok=True,parents=True)
        opath=out/f'ordinary_3_{seg}_{i}.json';bpath=out/f'bulk_3_{seg}_{i}.json'
        if opath.exists() and bpath.exists():continue
        md,route,V,kernels=make_graph(groups,pts,keys);n=len(V)
        wick=w.PolynomialWick(md,{f'k{j}':k for j,k in kernels.items()},cp.Exact,cp.NP)
        gs=list(range(n));seq=gs[1:]+[0]
        steps=[([(m,w.from_exact(v)) for m,v in V[j].items()],(f'k{j}',)) for j in range(1,n)]+[([((),w.one)],('k0',))]
        integ=integral(groups)
        ordinary=[];marked={}
        for cut in gs:
            for mark in [None,*gs]:
                choice={f'k{j}':'P' for j in gs};sgn=1
                if mark==cut:choice[f'k{cut}']='R';sgn=-1
                else:
                    choice[f'k{cut}']='K'
                    if mark is not None:
                        choice[f'k{mark}']='Pp';sgn=(-1)**(seq.index(mark)<seq.index(cut))
                rows=[]
                for m,raw in wick.evaluate(V[0],steps,choice).items():
                    blocks=defaultdict(dict)
                    for k,cf in raw.terms():blocks[k[:4]][(0,)*4+k[4:]]=sgn*cf
                    vals=[sum((w.ctx.from_dict(coeff)*integ(a,cut,mark,p) for a,coeff in blocks.items()),w.zero) for p in (0,1,2)]
                    if not any(vals):continue
                    fields=md.describe(m);num=str(w.to_sym(sgn*raw));vv=[str(w.to_sym(v)) for v in vals]
                    if mark is None:ordinary.append([cut,fields,num,*vv])
                    else:rows.append([fields,num,*vv])
                if mark is not None:marked[f'{cut}/{mark}']=rows
                print(seg,i,cut,mark,len(ordinary) if mark is None else len(rows),flush=True)
        opath.write_text(json.dumps(ordinary,separators=(',',':'))+'\n')
        bpath.write_text(json.dumps(dict(groups=groups,momenta=pts,columns=['fields','numerator','finite','pole1','pole2'],marked=marked),default=str,separators=(',',':'))+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('work',type=Path);p.add_argument('seg',type=int);p.add_argument('--groups',type=int,nargs='+',default=range(4));a=p.parse_args();run(a.work,a.seg,a.groups)
