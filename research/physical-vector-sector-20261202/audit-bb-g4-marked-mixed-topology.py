#!/usr/bin/env python3
"""Check marked topology tensors and all gl(3) exterior colors independently."""
import json,sys,sympy as S
from collections import defaultdict
from itertools import product
import numpy as np
doc=json.load(open(sys.argv[1]))
assert doc['number_of_checked_color_keys']==4
by=defaultdict(lambda:[S.zeros(4) for _ in range(3)])
for a in doc["results"][1]["packets"]["operator"]:
    for k,i,j,v in a["signed_engine_trace_entries"]:
        by[len(a["vertices"])+1][k][i,j]+=S.sympify(v)
I=S.I
mat=S.Matrix([[0,1,-I,0],[-1,0,0,-I],[I,0,0,-1],[0,I,1,0]])
for n,x in [(3,S.Rational(1,2)),(4,-S.Rational(5,6)),(5,S.Rational(1,3))]:
    assert by[n]==[-x*mat,x*mat,S.zeros(4)],by[n]
print('Exact topology matrix checks passed')

units=np.eye(9,dtype=np.int64).reshape(9,3,3)
ad=np.stack([np.stack([(a@b-b@a).ravel() for b in units],axis=1) for a in units])
target=[np.einsum('aij,bjk,ckl,dli->abcd',*(ad,)*4,optimize=True)]
target=target+[target[0].swapaxes(2,3),target[0].swapaxes(1,2)]
dual=[3*j+i for i,j in product(range(3),repeat=2)]
f=np.array([np.trace(a@(b@c-c@b)) for a,b,c in product(units,repeat=3)]).reshape(9,9,9)
for key,ln,abc in doc['color_graphs']:
    fs,ds=key
    assert not ds
    names=dict(zip('CDEG',range(4)));seen=set();args=[]
    for fac in fs:
        t=f
        for ax,l in enumerate(fac):
            if l in seen:t=np.take(t,dual,axis=ax)
            seen.add(l)
        args.extend([t,[names.setdefault(x,len(names)) for x in fac]])
    direct=np.einsum(*args,[0,1,2,3],optimize=True)
    assert (direct==sum(x*t for x,t in zip(abc,target))).all(),(key,abc)
print('Direct gl(3) dual-basis check passed for all 6561 assignments per key')
