#!/usr/bin/env python3
"""Order-five bulk-amplitude tree sewings, with full nonlinear input source."""
import argparse,json
from collections import Counter
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import combinations,permutations
from multiprocessing import Pool
from pathlib import Path
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
L=load('replay-open-derivative-g4-ordinary-bulk-lower')
A=L.A
C=load('census-open-derivative-g5-ordinary-outgoing')
W=load('fast-open-derivative-g5-mixed-upper-laurent')
OLD_CONFIGS=A.configs
OLD_WEIGHT=A.J.C.weight

def configs(n,which):
    if n<5:
        yield from OLD_CONFIGS(n,which)
        return
    assert which in ('Euler','rigid')
    E=A.E
    gg,g3,g4,gh,mix=E.M.gaugino_gluon(),E.C.W.g3,E.C.W.g4,E.M.ghost_gluon(),E.M.mixing()
    root=E.L.v_dd_vertex()
    # The order-one vector-antifield root is fixed; the unique mixing
    # vertex has order zero. Euler roots are unfixed and divided by
    # their number of cyclic vertices, not by total coupling degree.
    budget=n-(which=='rigid')
    min_g=2 if which=='Euler' else 1
    for q in range(budget//2+1):
        simple=budget-2*q
        for g in range(min_g,simple+1):
            for ghost in range(simple-g+1) if which=='rigid' else (0,):
                base=(gg,)*g+(g3,)*(simple-g-ghost)+(g4,)*q+(gh,)*ghost
                if which=='rigid':base+=(mix,)
                for v in sorted(set(permutations(base)),key=lambda xs:tuple(x.name for x in xs)):
                    label='cubic' if q==0 else 'quartic'
                    if which=='Euler':yield label,v[0],v[1:],S.Rational(1,len(v))
                    else:yield label,root,v,S.S.One

def permitted(src,seq,ex):
    species=tuple(sorted(set(ex)))
    budget=tuple(ex.count(f) for f in species)
    def pairs(v):
        # A.compute calls run with exactly sum(v.order for v in seq).
        # The nonnegative intrinsic term orders must therefore sum to zero.
        result={}
        for t in v.terms:
            if t.order:continue
            for i,j in permutations(range(len(t.slots)),2):
                rest=tuple(x for k,x in enumerate(t.slots) if k not in (i,j))
                if any(x.hat or x.f not in species for x in rest):continue
                m=tuple(sum(x.f==f for x in rest) for f in species)
                a,b=t.slots[i],t.slots[j]
                result[(a.f,a.hat,b.f,b.hat,m)]=(a,b,m)
        return list(result.values())
    rest=list(map(pairs,seq))
    for first,final,m in pairs(src):
        # At the distinguished insertion the first leg is outgoing;
        # on all subsequent vertices the first leg is incoming.
        live=[(first,m)]
        for slots in rest:
            d={}
            for start,v,inc in slots:
                for end,n in live:
                    q=tuple(a+b for a,b in zip(inc,n))
                    if all(a<=b for a,b in zip(q,budget)) and A.B.can_line(end,start):
                        d[(v.f,v.hat,q)]=(v,q)
            live=list(d.values())
            if not live:break
        if any(q==budget and A.B.can_line(v,final) for v,q in live):return True
    return False

def candidate_configs(n,ch):
    fields=('L','L') if ch=='Euler' else ('Vd','L')
    fields+=('V',)*(n-2)
    for label,t,v,w in configs(n,ch):
        if permitted(t,v,fields):yield label,t,v,w

def jobs(g,n,colors=None,channels=('Euler','rigid')):
    p,v,c=C.settings(g,False)
    if colors is not None:
        assert len(colors)==g+2
        c=tuple(colors)
    tree_sources={ch:A.A.N.G.P.F.relative_sources(ch=='Euler') for ch in channels}
    for spect in combinations(range(1,g),g-n+1):
        active=[j for j in range(g) if j not in spect]
        q=sum(p[j] for j in active)
        bm=np.array((-q,*p[active]))
        tm=(q,*p[list(spect)])
        assert not np.any(bm.sum(axis=0)) and np.array_equal(sum(tm),sum(p))
        for adj in (1,2,3):
            sc=(adj,*tuple(c[j+2] for j in spect))
            bc=(1,1,adj,*tuple(c[j+2] for j in active))
            for ch in channels:
                anti=ch=='Euler'
                kinds=('D' if anti else 'V',)+('V',)*len(spect)
                ff=('L' if anti else 'Vd','L')+('V',)*(n-2)
                ext=tuple((f,i,s) for i,(f,s) in enumerate(zip(ff,'CDEFG')))
                def tree(z):
                    vals=A.A.tree(anti,tm,(z,*v[list(spect)]),sc,kinds,len(spect)-1,c[:2],source=tree_sources[ch])
                    return S.expand(sum(vals.values()))
                if anti:
                    weight=tree(1)
                    if not weight:continue
                    spin=np.eye(4,dtype=int)[1]
                else:
                    weight=S.S.One
                    spin=tuple(complex(-tree(e)) for e in np.eye(4,dtype=int))
                    if not any(spin):continue
                bp=np.array((spin,*v[active]),dtype=complex)
                yield n,ch,''.join(map(str,spect)),(bm,bp,ext,bc,weight)

def setup(j):
    n,ch,s,(m,p,ext,col,w)=j
    return [n,ch,s,col,str(w),m.tolist(),[[str(A.J.dyadic(z)) for z in q] for q in p],ext]

def pack(r):
    return json.loads(json.dumps(r))

def run(j):
    A.configs=candidate_configs
    def weight(ck,c):
        return OLD_WEIGHT(ck,c) if len(c)<=6 else C.R.V.R.col(ck,c)
    A.J.C.weight=weight
    W.install()
    A.F.reduce=W.F.reduce
    ans=A.compute(j)
    ans['bulk_valence']=j[0]
    return ans

def main():
    p=argparse.ArgumentParser()
    p.add_argument('out',type=Path)
    p.add_argument('--valences',nargs='+',type=int,default=[2,3,4,5])
    p.add_argument('--spectators',nargs='+')
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--census',action='store_true')
    a=p.parse_args()
    assert set(a.valences)<={2,3,4,5}
    fn=lambda j:tuple(setup(j)[:3])+tuple(j[-1][3][2:])
    for n in (2,3):
        assert [pack(setup(j)) for j in jobs(4,n)]==[pack(setup(j)) for j in L.jobs(4,n)]
    old=[]
    for k in range(1,4):
        for ch in ('Euler','rigid'):old.extend(setup((4,ch,str(k),j)) for j in A.native_setup(4,ch,k))
    assert sorted(pack(x) for x in old)==sorted(pack(setup(j)) for j in jobs(4,4))
    todo=[j for n in a.valences for j in jobs(5,n) if not a.spectators or j[2] in a.spectators]
    if a.census:
        old_audits={}
        checks=[(2,3,'open-relative-g4-bulk-lower-with-numerators.json'),
                (4,4,'open-relative-g4-bulk-endpoints-with-numerators.json'),
                (2,3,'g5-bulk-lower.json')]
        for lo,hi,name in checks:
            tag=H/'out'/name
            if not tag.exists():continue
            total=0
            for row in json.loads(tag.read_text())['rows']:
                if 'bulk_valence' in row:n=row['bulk_valence']
                else:n=len(row['momentum'])
                assert lo<=n<=hi
                allowed={(label,t.name,tuple(vv.name for vv in v)) for label,t,v,w in candidate_configs(n,row['which'])}
                for label,t,v,stats in row['records']:
                    assert any(stats[:2]) and (label,t,tuple(v)) in allowed,(name,row['spectator'],label,t,v)
                    total+=1
            old_audits[name]=total
        c={n:{ch:dict(sorted(Counter((label,len(v)+1) for label,t,v,w in configs(n,ch)).items())) for ch in ('Euler','rigid')} for n in a.valences}
        out={'projection':'Primary order-five SU(2) relative derivative',
             'tree_sewings':[setup(j) for j in todo],
             'word_counts':{n:{ch:[[lbl,k,m] for (lbl,k),m in rows.items()] for ch,rows in cc.items()} for n,cc in c.items()}}
        out['prior_nonzero_word_rechecks']=old_audits
        out['species_allowed_word_counts']={n:{ch:len(list(candidate_configs(n,ch))) for ch in ('Euler','rigid')} for n in a.valences}
        a.out.write_text(json.dumps(out,indent=2)+'\n')
        print('surviving tree sewings',[(j[:3],j[3][3][2:]) for j in todo],flush=True)
        print('typed word counts',out['word_counts'],flush=True)
        print('species allowed',out['species_allowed_word_counts'],flush=True)
        return
    assert todo and len({fn(j) for j in todo})==len(todo)
    sig=sha256(json.dumps(list(map(setup,todo)),sort_keys=True).encode()).hexdigest()
    jn=a.out.with_suffix('.jsonl')
    seen={}
    k=lambda r:(r['bulk_valence'],r['which'],r['spectator'],*r['colors'])
    if jn.exists():
        for line in jn.read_text().splitlines():
            h,r=json.loads(line)
            assert h==sig and k(r) not in seen
            seen[k(r)]=r
    pending=[j for j in todo if fn(j) not in seen]
    print('Packets',len(seen),'complete;',len(pending),'pending',flush=True)
    if pending:
        with Pool(a.workers) as p,jn.open('a',buffering=1) as fp:
            for r in p.imap_unordered(run,pending,chunksize=1):
                fp.write(json.dumps([sig,r],separators=(',',':'))+'\n')
                seen[k(r)]=r
                print(k(r),len(r['routes']),r['total'][0],r['total'][2],flush=True)
    assert set(seen)==set(map(fn,todo))
    rr=[seen[i] for i in sorted(seen)]
    ss=[str(S.expand(sum(S.sympify(r['total'][i]) for r in rr))) for i in range(3)]
    a.out.write_text(json.dumps({'rows':rr,'sum':ss},separators=(',',':'))+'\n')

if __name__=='__main__':main()
