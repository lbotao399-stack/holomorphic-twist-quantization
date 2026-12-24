#!/usr/bin/env python3
"""Evaluate actual Wick color networks in the full SU(2) invariant vector."""
from argparse import ArgumentParser
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from pathlib import Path
from itertools import product
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
W=SourceFileLoader("fixed_wick",str(H/"replay-open-derivative-g5-ordinary-outgoing-wick.py")).load_module()
C=W.C
F="ABCDEFG"
eps=np.zeros((3,3,3),dtype=np.int64)
for a,b,c in product(range(3),repeat=3):
    eps[a,b,c]=(b-a)*(c-a)*(c-b)//2
delta=np.eye(3,dtype=np.int64)

@lru_cache(None)
def all_colors(key, exterior=F):
    fs,ds=key
    names={x for row in fs+ds for x in row}
    assert set(exterior)<=names,(key,names)
    assert len(names)<39
    indexes={x:i for i,x in enumerate(sorted(names,key=str))}
    args=[]
    for value,rows in ((eps,fs),(delta,ds)):
        for q in rows:args.extend((value,[indexes[x] for x in q]))
    val=np.einsum(*args,[indexes[x] for x in exterior],optimize="greedy",dtype=np.int64)
    val.flags.writeable=False
    return val

def main():
    p=ArgumentParser();p.add_argument('basis',type=Path);p.add_argument('out',type=Path)
    a=p.parse_args()
    basis=json.loads(a.basis.read_text())['7']
    D=np.array([[int(S.sympify(z)) for z in r] for r in basis['inverse']],dtype=np.int64)
    points=tuple(np.array(basis['probes'],dtype=np.int64).T-1)
    colors=np.array(list(product((1,2,3),repeat=7)),dtype=np.int64)
    columns=[]
    for f,d in basis['basis']:
        v=np.ones(len(colors),dtype=np.int64)
        if f:
            aa,b,c=(colors[:,j] for j in f);v*=(b-aa)*(c-aa)*(c-b)//2
        for i,j in d:v*=colors[:,i]==colors[:,j]
        columns.append(v)
    B=np.array(columns,dtype=np.int64).T
    seen=set()
    results={}
    def replacing(key,colors):
        seen.add(key)
        return previous(key,colors)
    cases=[('gauge',('mix','gg'),4,6),('rigid',('4g',),3,5)]
    for fam,word,o,n in cases:
        seen.clear()
        colors_impl=(C.G if fam=="gauge" else C.R).R.evaluate.__globals__
        previous=colors_impl['outgoing_weight']
        colors_impl['outgoing_weight']=replacing
        try:
            k,row=W.worker((fam,5,False,word,o,n,True,1,0,True))
        finally:
            colors_impl['outgoing_weight']=previous
        assert seen and row[6],fam
        nd=0; nonzero=0
        for key in seen:
            v=all_colors(key)
            assert np.array_equal((B@D@v[points]).reshape((3,)*7),v)
            nonzero+=int(np.any(v))
            for p in basis['probes']:
                assert int(v[tuple(x-1 for x in p)])==previous(key,tuple(p)),(fam,key,p)
                nd+=1
        results[fam]={"ordinary_vertex_word":word,"distinct_actual_color_networks":len(seen),
                      "nonzero_full_color_networks":nonzero,"fixed_probe_agreement_checks":nd,
                      "full_tensor_component_reconstruction_checks":len(seen)*3**7}
    a.out.write_text(json.dumps(results,indent=1)+'\n')
    print(results,flush=True)
if __name__=="__main__":main()
