#!/usr/bin/env python3
"""Direct nonlinear two-gaugino and vector-antifield pair sewings at SU(2) color."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import permutations, product
from multiprocessing import Pool
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
R=SourceFileLoader('rigid_uv',str(H/'replay-open-derivative-g5-nonlinear-rigid-su2-uv.py')).load_module()
A,M,N=R.A,R.M,R.N
FAMILIES=('gluino-pair','vector-antifield')

def typed_run(engine,src,seq,ext,order):
    """Orient the cycle and assign external legs only after passing a species prefix check."""
    ext=tuple(ext)
    fields=tuple(sorted({f for f,_,_ in ext}))
    ix={f:i for i,f in enumerate(fields)}
    groups=tuple(tuple(e for e,(f,_,_) in enumerate(ext) if f==name) for name in fields)
    cap=tuple(map(len,groups))
    n=len(seq)+1
    assert n>=2
    budget=order-sum(v.order for v in seq)
    res=defaultdict(lambda:defaultdict(dict))
    def choices(v):
        for t in v.terms:
            for a,b in permutations(range(len(t.slots)),2):
                outs=tuple((j,ix[s.f]) for j,s in enumerate(t.slots) if j not in (a,b)
                           and s.f in ix and not s.hat)
                if len(outs)!=len(t.slots)-2:continue
                counts=Counter(i for j,i in outs)
                if any(counts[i]>cap[i] for i in counts):continue
                yield t,a,b,outs,tuple(counts[i] for i in range(len(cap)))
    prepared=tuple(tuple(choices(v)) for v in (src,*seq))
    orders=tuple(product(*(tuple(permutations(q)) for q in groups)))
    def go(ts,path,lines,slot,counts,g,tail):
        k=len(ts)
        if k==n:
            if counts!=cap or g!=budget or not M.B.can_line(tail,ts[0].slots[path[0][1]]):return
            ll=lines+(((n-1,path[-1][1]),(0,path[0][1])),)
            for ps in orders:
                pp=tuple(map(iter,ps))
                assign={(u,j):next(pp[i]) for u,j,i in slot}
                engine.evaluate(ts,path,ll,assign,ext,res)
            return
        previous=path[-1][0 if k==1 else 1]
        for t,a,b,o,c in prepared[k]:
            s=tuple(x+y for x,y in zip(counts,c))
            if any(x>y for x,y in zip(s,cap)) or g+t.order>budget:continue
            if not M.B.can_line(tail,t.slots[a]):continue
            go(ts+(t,),path+((a,b),),lines+(((k-1,previous),(k,a)),),
               slot+tuple((k,j,i) for j,i in o),s,g+t.order,t.slots[b])
    for t,a,b,o,c in prepared[0]:
        go((t,),((a,b),),(),tuple((0,j,i) for j,i in o),c,t.order,t.slots[a])
    return res

@lru_cache(None)
def configs(n,channel):
    return tuple((t,s,e) for q,t,s,e in A.four_census(order=n) if q==channel)

def work(j):
    label,channel,mom,pol,w,c=j
    M.C.weight=A.weight
    assert channel in FAMILIES and len(mom)==4 and len(label)==2
    tot=[S.S.Zero,S.S.Zero]
    words=[]
    used=0
    for src,seq,ext in configs(len(mom),channel):
        if not seq:continue  # original one-line terms are scaleless
        e=N.Pruned(mom,pol,w,c,True)
        typed_run(e,src,seq,ext,len(mom))
        val=[S.expand(sum((M.dyadic(r.get(i,0)) for r in e.rows.values()),S.S.Zero)
                      *z/M.M.P.D.ANGULAR_SCALE) for i,z in ((0,1),(1,-2))]
        if any(val):words.append([src.name,[x.name for x in seq],*map(str,val)])
        for i,z in enumerate(val):tot[i]+=z
        used+=e.used
    return [channel,label,c,str(M.dyadic(w)),used,[str(S.expand(-x/4)) for x in tot],words]

def main():
    p=ArgumentParser()
    for n in ('basis','reference_dir','out'):p.add_argument(n,type=Path)
    p.add_argument('--workers',type=int,default=4)
    a=p.parse_args()
    pts=tuple(map(tuple,json.loads(a.basis.read_text())['physical_rank7_probes']))
    fixed=A.E.M.V.R.settings(5)[2]
    probes=[[j for j in A.E.sewings(5,c) if j[1] in FAMILIES and len(j[0])==2] for c in pts]
    unique={}
    for group in probes:
        for j in group:
            k=R.key(j)
            if k in unique:assert A.E.exact(unique[k])==A.E.exact(j)
            unique[k]=j
    sig=sha256(json.dumps(list(map(A.E.exact,unique.values())),sort_keys=True).encode()).hexdigest()
    prior={}
    for l in ('12','13','23','24','34'):
        for r in json.loads((a.reference_dir/f'g5-nonlinear-word-{l}-summary.json').read_text())['packets']:
            k=(r['family'],r['pair'],tuple(r['colors']))
            assert k not in prior
            prior[k]=tuple(map(S.sympify,(r['literal_pole'],r['literal_explicit_hat_finite'])))
    historic={R.key(j):prior[R.key(j)[:3]] for j in probes[pts.index(fixed)]}
    assert len(historic)==len(prior)==10
    got={}
    jn=a.out.with_suffix('.jsonl')
    if jn.exists():
        for h,r in map(json.loads,jn.read_text().splitlines()):
            k=r[0],r[1],tuple(r[2]),r[3]
            assert h==sig and k in unique and k not in got
            got[k]=r
    todo=[j for k,j in unique.items() if k not in got]
    with Pool(a.workers) as pool,jn.open('a',buffering=1) as f:
        for row in pool.imap_unordered(work,todo,chunksize=1):
            k=row[0],row[1],tuple(row[2]),row[3]
            if k in historic:assert tuple(map(S.sympify,row[5]))==historic[k],(row,historic[k])
            got[k]=row
            f.write(json.dumps([sig,row],separators=(',',':'))+'\n')
            print(len(got),len(unique),k,row[5],flush=True)
    assert set(got)==set(unique)
    a.out.write_text(json.dumps({'scope':'Nonlinear two-vector exterior pair sewings, not triple sewings or the full Ward sum.',
        'historical_fixed_scalar_comparisons':2*len(historic),
        'physical_probe_sewings':[[c,list(map(R.key,js))] for c,js in zip(pts,probes)],
        'literal_pole_and_explicit_hat_each_probe':{ch:[
            [str(S.expand(sum((S.sympify(got[R.key(j)][5][i]) for j in js if j[1]==ch),S.S.Zero)))
             for i in (0,1)] for js in probes] for ch in FAMILIES},
        'independent_loop_packets':len(got),'rows':[got[k] for k in sorted(got)]},indent=1)+'\n')
if __name__=='__main__':main()
