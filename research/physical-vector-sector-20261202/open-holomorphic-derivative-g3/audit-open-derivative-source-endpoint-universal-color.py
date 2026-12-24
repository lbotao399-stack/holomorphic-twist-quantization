#!/usr/bin/env python3
"""Check the cubic source identity without SU(2)-specific color relations."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import combinations
from pathlib import Path
import json
import sys
import numpy as np

ROOT=Path(__file__).resolve().parent
T=SourceFileLoader("tensor_audit",str(ROOT/"audit-open-derivative-source-endpoint-full-tensor.py")).load_module()
E=T.E

def color(t,perm):
    external="ABCDE"
    ws={k:k for k in external}
    def root(x):
        ws.setdefault(x,x)
        if ws[x]!=x:ws[x]=root(ws[x])
        return ws[x]
    def union(a,b):
        a,b=root(a),root(b)
        if a!=b:ws[b]=a
    for name,j in zip(t.slots,perm):union(name.col,external[j+2])
    fs=[]
    for rt in t.colour:
        if rt[0]=="d":union(*rt[1:])
        else:fs.append(rt)
    assert len(fs)==1
    ext=defaultdict(list)
    for e in external:ext[root(e)].append(e)
    assert all(root(x) in ext for x in ws)
    rs=[root(x) for x in fs[0]]
    if len(set(rs))<3:return None
    for k in rs:
        assert len(ext[k])==1,(t.colour,ext,rs)
    abc=tuple(ext[k][0] for k in rs)
    de=tuple(c for c in external if c not in abc)
    assert root(de[0])==root(de[1])
    s=(-1)**sum(abc[i]>abc[j] for i,j in combinations(range(3),2))
    return de,s

def pack(vertices):
    table=defaultdict(lambda:np.zeros((4,4,4,12,12),dtype=np.complex128))
    for t in vertices:
        if t.hat_mom or any(x.hat for x in t.slots):continue
        for j in ((0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)):
            if tuple("LVV"[k] for k in j)!=tuple(x.f for x in t.slots):continue
            col=color(t,j)
            if col is None:continue
            de,w=col
            v=t.tensor.transpose((*map(j.index,range(3)),3,4))
            a,b=(j[k] for k in t.mom_slots)
            for mu in range(4):
                for nu in range(4):
                    i,k=sorted((4*a+mu,4*b+nu))
                    table[de][:,:,:,i,k]+=w*v[:,:,:,mu,nu]
    result={}
    for c,z in table.items():
        v=16*z
        assert np.max(np.abs(v))<2**20
        np.testing.assert_array_equal(v.real,np.rint(v.real))
        np.testing.assert_array_equal(v.imag,np.rint(v.imag))
        result[c]=v
    return result

def main():
    terms=[E.linear_source("linear-vector").terms,E.linear_source("Euler-linear").terms,E.explicit_source().terms,
           [t for t in E.W.C.vertices_and_source("rigid")[1].terms if t.order==1 and len(t.slots)==3]]
    packs=list(map(pack,terms))
    keys=list(combinations("ABCDE",2))
    assert set().union(*(p.keys() for p in packs))<=set(keys)
    failures={}
    for k in keys:
        z=sum(p.get(k,0) for p in packs[:3])-packs[3].get(k,0)
        if np.count_nonzero(z):failures["".join(k)]=int(np.count_nonzero(z))
    o={"invariant_terms":["adjoint_delta_times_one_f"],"tested_color_pair_labels":keys,
       "coefficients_checked":len(keys)*4**3*(12*13//2),"nonzero_differences":failures,
       "nonzero_coefficient_counts":[sum(int(np.count_nonzero(v)) for v in p.values()) for p in packs]}
    Path(sys.argv[1]).write_text(json.dumps(o,indent=2)+"\n")
    print(o,flush=True)
    assert not failures
if __name__=="__main__":main()
