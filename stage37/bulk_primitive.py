"""Graft the quadratic coefficients onto a cubic vertex and extract the local three-field coefficient."""
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import argparse,gzip,json,sys
import sympy as s
from bulk_cubic import graft
from bulk_family import clean, analyze, names_to_mono
from marked_bulk import HERE, cp, oi
sys.path.insert(0,str(HERE.parent/'stage34/gauge_family'))
import holo_exact as hx

def primitive(md,poly,order):
    solver=hx.HoloSolver(md,order)
    logs=list(oi.LOG.values())
    # The cut integrals are linear in the individual proper-time logarithms.
    coeff={k:s.expand(v) for k,v in poly.items()}
    answer=defaultdict(int);classes=defaultdict(int)
    for l in [s.S.One,*logs]:
        block={m:(v.subs(dict.fromkeys(logs,0)) if l==1 else v.coeff(l)) for m,v in coeff.items()}
        block={m:cp.Exact.const(x) for m,x in block.items() if x}
        if not block:continue
        j,cl,ok=solver.primitive(block);assert ok
        for m,v in j.items():answer[m]+=l*v.sym()
        for m,v in solver.iota(cl).items():classes[m]+=l*v.sym()
    return clean(answer),clean(classes)

def compute(work,seg):
    directory=work/'bulk-polynomial'
    records=[json.load((directory/f'bulk_3_{seg}_{i}.json').open()) for i in range(4)]
    ordrows=[json.load((directory/f'ordinary_3_{seg}_{i}.json').open()) for i in range(4)]
    points={p:tuple(map(s.sympify,v)) for p,v in records[0]['momenta'].items()}
    q=json.load((work/f'ordinary-symbolic/identity_2_{seg}.json').open())
    md,D,B,_,M,K,dt,diff=analyze(points,ordrows,records)
    md.coef={'p1':(0,1,0),'p2':(0,0,1),'p3':(0,-1,-1)}
    def rows(poly):return [[md.describe(m),str(v)] for m,v in sorted(poly.items())]
    edges={k:graft(q[k],points) for k in ('ordinary','marked','F','J')}
    assert not diff(M(D),edges['ordinary'],-1)
    assert not diff(diff(M(B),dt(D)),edges['marked'],-1)
    def solve(poly):
        assert not M(poly)
        base=K(poly);rem=diff(poly,M(base))
        if not rem:return base,{}
        # Averages of the three cyclic orderings preserve the oriented trace.
        ans=defaultdict(int);cl=defaultdict(int)
        for rot in range(3):
            legs=list(points);order=legs[rot:]+legs[:rot]
            a,b=primitive(md,rem,order)
            for k,v in a.items():ans[k]+=v/3
            for k,v in b.items():cl[k]+=v/3
        ans=diff(base,clean(ans),-1);cl=clean(cl)
        assert not diff(diff(poly,M(ans)),cl)
        return ans,cl
    corrected=diff(D,edges['F']);print('closed ordinary',len(corrected),flush=True)
    F,cls=solve(corrected)
    print('ordinary primitive / class',len(F),len(cls),flush=True)
    assert not cls
    corrected=diff(diff(B,dt(F)),edges['J'])
    print('closed family',len(corrected),flush=True)
    J,cls=solve(corrected)
    print('family primitive / class',len(J),len(cls),flush=True)
    result=dict(momentum={k:list(map(str,v)) for k,v in points.items()},ordinary=rows(D),marked=rows(B),
                ordinary_tree=rows(edges['ordinary']),marked_tree=rows(edges['marked']),
                graft_quadratic_F=rows(edges['F']),graft_quadratic_J=rows(edges['J']),F=rows(F),J=rows(J),
                coupling_remainder=rows(cls))
    dest=directory/f'identity_3_{seg}.json'
    dest.write_text(json.dumps(result,separators=(',',':'))+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('work',type=Path);p.add_argument('seg',type=int);a=p.parse_args();compute(a.work,a.seg)
