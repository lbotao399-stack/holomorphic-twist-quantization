"""Power counterterms from uncut quadratic graphs in the family of gauges.

The additional proper time on a marked propagator is inserted before the
Schwinger integrations. A row contains the residues of the unmarked or
once-marked amplitude. These are used on the heat-smeared cubic tree.
"""
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import argparse,json
import sympy as s
from marked_bulk import cp, make_graph, sm, oi
from wick import Wick

@lru_cache(None)
def moment(alpha,route,mark,pole):
    n=len(route)
    poly,times=oi.integrand(alpha,route,2-n-pole-int(mark is not None))
    total=0
    for powers,coef in s.Poly(poly,*times,oi.U).terms():
        if not coef:continue
        ex=list(powers[:-1])
        if mark is not None:ex[mark]+=1
        value,log=oi.F_param(0,tuple(ex),powers[-1]); assert not log
        total+=coef*value
    return s.expand(total)

def compute(seg):
    p=tuple(cp.ring.BASE[4:8]);points={'p1':p,'p2':tuple(-x for x in p)}
    keys=sm.ML.install(seg,sm.T,'bulk_ct_');rows=[]
    for groups in ((('p1',),('p2',)),(('p1','p2'),),(('p2','p1'),)):
        md,route,V,ker=make_graph(groups,points,keys)
        n=len(V);labs=list(range(n)); wick=Wick(md,{f'k{j}':v for j,v in ker.items()},cp.Exact,cp.NP)
        steps=[([(m,v.sym()) for m,v in V[j].items()],[f'k{j}']) for j in range(1,n)]+[([((),s.S.One)],['k0'])]
        for mark in [None,*labs]:
            fields=[]
            for mon,raw in wick.evaluate(V[0],steps,{f'k{j}':'Pp' if j==mark else 'P' for j in labs}).items():
                terms=s.Poly(raw,*cp.QSYM).terms()
                vals=[s.expand(sum(a*moment(v,route,mark,k) for v,a in terms)) for k in (1,2)]
                if any(vals):fields.append([md.describe(mon),*map(str,vals)])
            rows.append(dict(groups=groups,mark=mark,poles=fields))
            print(seg,groups,mark,len(fields),flush=True)
    return rows
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('out',type=Path);a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    for seg in (1,2):
        out=a.out/f'bulk_power_{seg}.json';out.write_text(json.dumps(compute(seg),separators=(',',':'))+'\n')
