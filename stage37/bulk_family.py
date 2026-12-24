"""Ordinary and marked one-loop bulk cuts in the same oriented colour face.

The external Koszul differential acts on the unprojected fields only after
the Wick contractions and proper-time integration. The saved test compares
its image with the variation of the ordinary cut defect.
"""
import argparse
from collections import defaultdict
from functools import lru_cache
import json
from pathlib import Path

import sympy as s
from marked_bulk import HERE, cp, oi, sm, make_graph, modes
from wick import Wick

@lru_cache(None)
def ordinary_moment(q, routing, cut):
    # A single heat cut in a quartic tadpole leaves no proper-time integrals.
    if len(routing)==1:
        expr,times=oi.integrand(q,routing,2)
        return expr.subs({oi.U:1,times[0]:1})
    return oi.local_parts(q,routing)[cut+1]

def ordinary(groups,points,keys):
    md,route,verts,kernels=make_graph(groups,points,keys)
    n=len(verts)
    wick=Wick(md,{f'k{i}':k for i,k in kernels.items()},cp.Exact,cp.NP)
    steps=[([(m,v.sym()) for m,v in verts[i].items()],[f'k{i}']) for i in range(1,n)]
    steps.append(([((),s.S.One)],['k0']))
    rows=[]
    for c in range(n):
        vals=wick.evaluate(verts[0],steps,{f'k{i}':('K' if i==c else 'P') for i in range(n)})
        for mon,raw in vals.items():
            finite=s.expand(sum(v*ordinary_moment(q,route,c) for q,v in s.Poly(raw,*cp.QSYM).terms()))
            if finite:
                rows.append([c,md.describe(mon),str(raw),str(finite)])
    return rows

def names_to_mono(md,labels):
    ids=[]
    for lab in labels:
        field,mode=lab[:-1].split('(')
        ids.append(md.idx[mode]*cp.NP+cp.MC.NAMES.index(field))
    sign=(-1)**sum(md.S.par[a]*md.S.par[b] for i,a in enumerate(ids) for b in ids[i+1:] if a>b)
    return tuple(sorted(ids)),sign

def clean(raw):
    return {k:a for k,v in raw.items() if (a:=s.expand(v))!=0}

def ext_apply(op,poly):
    out=defaultdict(int)
    for mon,value in poly.items():
        for target,w in op({mon:cp.Exact.const(1)}).items():
            out[target]+=w.sym()*value
    return clean(out)

def analyze(points,ordinary_rows,marked):
    import sys
    sys.path.insert(0,str(HERE.parent/'stage31/oneloop'))
    import ol_engine as ol
    md=modes({},points,{p:(0,1) for p in points})
    M=ol.free_derivation(md,list(points))
    order=list(points)
    rotations=[ol.homotopy_K(md,order[i:]+order[:i]) for i in range(len(order))]
    def K(poly):
        return md.S.scale(cp.Exact.const(s.Rational(1,len(order))),md.S.add(*(fn(poly) for fn in rotations)))
    diff=lambda a,b,sg=1:clean({k:a.get(k,0)-sg*b.get(k,0) for k in set(a)|set(b)})
    def load(rows):
        result=defaultdict(int)
        for labels,value in rows:
            k,sign=names_to_mono(md,labels)
            result[k]+=s.sympify(value)*sign
        return clean(result)
    D=load((r[1],r[3]) for rows in ordinary_rows for r in rows)
    B=load((r[0],r[2]) for g in marked for rs in g['marked'].values() for r in rs)
    Mp=lambda pol:ext_apply(M,pol)
    Kp=lambda pol:ext_apply(K,pol)
    dt=lambda pol:clean({k:s.diff(v,sm.T) for k,v in pol.items()})
    F=Kp(D)
    return md,D,B,F,Mp,Kp,dt,diff

def main():
    p=argparse.ArgumentParser()
    p.add_argument('work',type=Path)
    p.add_argument('--legs',type=int,choices=[2,3],default=2)
    p.add_argument('--seg',type=int,default=1)
    p.add_argument('--symbolic',action='store_true')
    args=p.parse_args()
    source='bulk-symbolic' if args.symbolic else 'bulk-sparse'
    files=sorted((args.work/source).glob(f'bulk_{args.legs}_{args.seg}_*.json'))
    assert len(files)==(2 if args.legs==2 else 4)
    marked=[json.loads(f.read_text()) for f in files]
    points={p:tuple(map(s.sympify,v)) for p,v in marked[0]['momenta'].items()}
    keys=sm.ML.install(args.seg,sm.T,'family_ordinary_')
    work=args.work/('ordinary-symbolic' if args.symbolic else 'ordinary-bulk')
    work.mkdir(exist_ok=True)
    allrows=[]
    for i,record in enumerate(marked):
        path=work/f'ordinary_{args.legs}_{args.seg}_{i}.json'
        if not path.exists():
            rows=ordinary(record['groups'],points,keys)
            path.write_text(json.dumps(rows,separators=(',',':'))+'\n')
        allrows.append(json.loads(path.read_text()))
    md,D,B,F,M,K,dt,diff=analyze(points,allrows,marked)
    as_rows=lambda a:[[md.describe(m),str(s.factor(v))] for m,v in sorted(a.items())]
    diag={'ordinary':D,'marked':B,'ordinary_closed':M(D),'ordinary_minus_MK':diff(D,M(F)),
          'Mmarked_minus_dtordinary':diff(M(B),dt(D)),'Mmarked_plus_dtordinary':diff(M(B),dt(D),-1)}
    if args.legs==2:
        closed=diff(B,dt(F))
        local=K(closed)
        diag.update(F=F,marked_minus_dtF=closed,J=local,closed_check=M(closed),projected_remainder=diff(closed,M(local)))
        if args.symbolic:
            import sys
            sys.path.insert(0,str(HERE.parent/'stage34/gauge_family'))
            import holo_exact as hx
            md.coef={'p1':(0,1,0),'p2':(0,-1,0)}
            logs=tuple(oi.LOG.values())
            blocks=[(1,{m:v.subs(dict.fromkeys(logs,0)) for m,v in closed.items()})]
            blocks.extend((l,{m:v.coeff(l) for m,v in closed.items()}) for l in logs)
            assert not diff(closed,{m:sum(l*z[m] for l,z in blocks) for m in closed})
            assert not M(D) and not diff(D,M(F)) and not M(closed)
            primitive=defaultdict(int)
            lifted=defaultdict(int)
            for order in (['p1','p2'],['p2','p1']):
                solver=hx.HoloSolver(md,order)
                for log,poly in blocks:
                    x={m:cp.Exact.const(val) for m,val in poly.items() if val}
                    if not x:continue
                    j,cls,ok=solver.primitive(x)
                    assert ok
                    for m,val in j.items():primitive[m]+=log*val.sym()/2
                    for m,val in solver.iota(cls).items():lifted[m]+=log*val.sym()/2
            local=clean(primitive);coupling=clean(lifted)
            assert not diff(diff(closed,M(local)),coupling) and not M(coupling)
            diag.update(J=local,projected_remainder=coupling)
    for name,values in diag.items():
        print(name,len(values),as_rows(values)[:1],flush=True)
    (work/f'identity_{args.legs}_{args.seg}.json').write_text(json.dumps({k:as_rows(v) for k,v in diag.items()},separators=(',',':'))+'\n')

if __name__=='__main__':main()
