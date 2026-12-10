#!/usr/bin/env python3
"""Resume the nonlinear incoming packets at the fixed order-five probe."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import permutations
from multiprocessing import Pool
from pathlib import Path
import json

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
E=load('check-open-derivative-g5-nonlinear-exterior-census')
M=E.M
R=load('fast-open-derivative-g5-mixed-upper-laurent')
OLD_CENSUS=M.C.census
OLD_WEIGHT=M.C.weight

def four_census(nonderivative=False,box_only=False,order=4,barred=False):
    if order<=3:
        yield from OLD_CENSUS(nonderivative,box_only,order,barred)
        return
    assert order==4 and not nonderivative and not box_only and not barred
    G,X,B,L=M.C.G,M.C.X,M.C.B,M.C.L
    F=M.C.M
    ff=G.P.F.relative_sources(False)
    fa=G.P.F.relative_sources(True)
    gg,gh,mix=F.gaugino_gluon(),F.ghost_gluon(),F.mixing()
    g3,g4=G.P.F.R.R.g3,G.P.F.R.R.g4
    vdd=L.v_dd_vertex()
    configs=(
      ('gluino-pair',ff,(gg,gg),(gg,g3,g4),('L','L','V','V')),
      ('source-minus',fa,(),(g3,g4),('D','V','V','V')),
      ('bulk-plus',ff,(X.U.jrigid(0),),(g3,g4),('D','V','V','V')),
      ('bulk-minus',ff,(X.U.jrigid(1),),(g3,g4),('D','V','V','V')),
      ('gauge-plus',ff,(X.U.jgauge(0),mix),(gg,gh,g3,g4),('D','V','V','V')),
      ('gauge-minus',ff,(X.U.jgauge(1),mix),(gg,gh,g3,g4),('D','V','V','V')),
      ('vector-antifield',ff,(vdd,gg,mix),(gg,gh,g3,g4),('L','Vd','V','V')),
    )
    for channel,sources,base,verts,kinds in configs:
        budget=order-sum(v.order for v in base)
        cases=set()
        for extra in L.sequences(verts,budget):
            if sum(v.order for v in extra)<=budget:
                cases.update(permutations(base+tuple(extra)))
        ext=tuple((f,i,'CDEF'[i]) for i,f in enumerate(kinds))
        for seq in sorted(cases,key=lambda x:tuple(t.name for t in x)):
            power=order-sum(x.order for x in seq)
            size=order+2-sum(len(v.terms[0].slots)-2 for v in seq)
            assert all(len(t.slots)==len(v.terms[0].slots) for v in seq for t in v.terms)
            for src in sources.values():
                terms=[t for t in src.terms if t.order==power and len(t.slots)==size]
                if terms:yield channel,B.Vertex(src.name,terms,0),seq,ext

def weight(ck,col):
    if len(col)<=5:return OLD_WEIGHT(ck,col)
    return M.V.R.col(ck,col)

def work(job):
    if job[1] in ('gauge-plus','gauge-minus'):
        # Source-anchored gauge/ghost-gluino sectors cannot connect when
        # every remaining external field is a vector or inert antifield.
        # See check-open-derivative-g5-gauge-antifield-cycle-zero.py.
        pair,channel,mom,pol,coef,colors=job
        assert len(mom)==4
        return {'pair':pair,'family':channel,'colors':colors,'p':mom.tolist(),
                'exterior_coefficient':str(M.dyadic(coef)),'checks':0,
                'counts':{'raw':0,'uv':0},'routes':[],'total':['0','0','0'],
                'zero_by_internal_species':True}
    old_reduce=M.F.reduce
    M.C.census=four_census
    M.C.weight=weight
    if len(job[2])==4:
        R.install()
        M.F.reduce=R.F.reduce
    try:return M.arcs(job)
    finally:M.F.reduce=old_reduce

def main():
    p=ArgumentParser()
    p.add_argument('output',type=Path)
    p.add_argument('--journal',type=Path,required=True)
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--only',nargs='+')
    p.add_argument('--family',nargs='+')
    p.add_argument('--census',action='store_true')
    a=p.parse_args()
    tasks=[j for j in E.sewings(5) if (not a.only or j[0] in a.only) and (not a.family or j[1] in a.family)]
    assert tasks
    spec=json.dumps(list(map(E.exact,tasks)),sort_keys=True)
    code_hash=sha256(spec.encode()).hexdigest()
    def key(j):return (j[0],j[1],tuple(j[-1]))
    keys={key(j) for j in tasks}
    assert len(keys)==len(tasks)
    if a.census:
        from collections import Counter
        print(sorted(Counter((ch,len(seq)+1) for ch,src,seq,ext in four_census()).items()))
        return
    got={}
    if a.journal.exists():
        for line in a.journal.read_text().splitlines():
            h,r=json.loads(line)
            k=(r['pair'],r['family'],tuple(r['colors']))
            assert h==code_hash and k in keys and k not in got
            got[k]=r
    todo=[j for j in tasks if key(j) not in got]
    if todo:
        with a.journal.open('a',buffering=1) as f, Pool(a.workers) as pool:
            for row in pool.imap_unordered(work,todo,chunksize=1):
                k=(row['pair'],row['family'],tuple(row['colors']))
                got[k]=row
                f.write(json.dumps([code_hash,row],separators=(',',':'))+'\n')
                print(k,row['total'][0],row['total'][2],len(row['routes']),flush=True)
    assert set(got)==keys
    a.output.write_text(json.dumps([got[k] for k in sorted(got)],separators=(',',':'))+'\n')

if __name__=='__main__':main()
