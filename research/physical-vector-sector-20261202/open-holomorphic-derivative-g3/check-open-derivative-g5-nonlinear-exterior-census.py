#!/usr/bin/env python3
"""Exact exterior pair/triple sewing data at the order-five relative probe."""
from argparse import ArgumentParser
from collections import Counter
from importlib.machinery import SourceFileLoader
from itertools import combinations
from pathlib import Path
import json
import numpy as np

H=Path(__file__).resolve().parent
M=SourceFileLoader('nonlinear4',str(H/'replay-open-derivative-g4-nonlinear-incoming.py')).load_module()
def sewings(order,colors=None):
    assert order in (4,5)
    p,v,c=M.V.R.settings(order)
    if colors is not None:
        assert len(colors)==order+2
        c=tuple(colors)
    A,B,*colors=c
    assert len(p)==len(v)==len(colors)==order
    total=p.sum(axis=0)
    vectors=tuple(range(1,order))
    sig=np.array([M.C.M.C4@g for g in M.C.M.GAM])
    for i,j in combinations(range(order),2):
        for a in M.SLOT3:
            remaining=[k for k in vectors if k not in (i,j)]
            zz=tuple(v[k] for k in remaining)
            cols=tuple(colors[k] for k in remaining)
            tail=[p[k] for k in remaining]
            if i==0:
                z=M.f(a,colors[j],colors[0])
                pp=np.array((p[0]+p[j],*tail))
                spin=np.einsum('m,mab->ab',v[j],sig)@v[0]
                cc=(A,B,a,*cols)
                families=[(name,zz,z*spin[spin_index]) for name,spin_index in
                          (('source-minus',1),('bulk-minus',1),('bulk-plus',0),('gauge-minus',1),('gauge-plus',0))]
            else:
                z=M.f(a,colors[i],colors[j])
                pp=np.array((p[0],p[i]+p[j],*tail))
                cc=(A,B,colors[0],a,*cols)
                glu=np.zeros(4,complex)
                for t in (0,1):glu[t]=-2*v[i]@M.C.X.U.jrigid(t).terms[0].tensor@v[j]
                q=(-p[i]-p[j],p[i],p[j])
                vg=np.array(tuple(map(complex,M.O.K.vector_gradient(q,(v[i],v[j])))))
                assert np.array_equal(vg,M.O.vgrad(q,(v[i],v[j])))
                families=[('gluino-pair',(v[0],glu,*zz),z),('vector-antifield',(v[0],vg,*zz),z)]
            assert np.array_equal(pp.sum(axis=0),total)
            for name,pol,wt in families:
                if wt and all(np.any(u) for u in pol):
                    yield f'{i}{j}',name,pp,pol,wt,cc
    for ids in combinations(vectors,3):
        extra=[k for k in vectors if k not in ids]
        for a in M.SLOT3:
            gg=M.quartic((a,*(colors[k] for k in ids)),tuple(v[k] for k in ids))
            if not np.any(gg):continue
            pp=np.array((p[0],p[list(ids)].sum(axis=0),*[p[k] for k in extra]))
            assert np.array_equal(pp.sum(axis=0),total)
            yield (''.join(map(str,ids)),'vector-antifield',pp,(v[0],gg,*(v[k] for k in extra)),
                   1,(A,B,colors[0],a,*(colors[k] for k in extra)))

def exact(j):
    pair,ch,p,pol,co,cols=j
    conv=lambda z:str(M.dyadic(complex(z)))
    return {'exterior_slots':pair,'family':ch,'momenta':p.tolist(),
            'projectors':[[conv(z) for z in x] for x in pol],'coefficient':conv(co),'colors':cols}

def main():
    ap=ArgumentParser()
    ap.add_argument('dest',type=Path)
    a=ap.parse_args()
    old=list(map(exact,M.jobs()))
    new=list(map(exact,sewings(4)))
    assert old==new and len(old)==17
    items=list(map(exact,sewings(5)))
    keys={(d['exterior_slots'],d['family'],d['colors']) for d in items}
    assert len(keys)==len(items)
    checks=[]
    for d in items:
        ps=d['momenta']
        squares={sum(x*x for x in [sum(ps[j][i] for j in t) for i in range(4)])
                 for n in range(1,len(ps)+1) for t in combinations(range(len(ps)),n)}
        assert min(squares)>0
        checks.append(len(squares))
    data={'order_four_exact_controls':len(old),'order_five_sewings':len(items),
          'by_family':dict(Counter(d['family'] for d in items)),'distinct_subset_squares':checks,'sewings':items}
    a.dest.write_text(json.dumps(data,indent=2)+'\n')
    print(data['order_five_sewings'],data['by_family'],flush=True)

if __name__=='__main__':main()
