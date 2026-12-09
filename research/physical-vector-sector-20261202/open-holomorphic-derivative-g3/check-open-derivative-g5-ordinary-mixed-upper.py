#!/usr/bin/env python3
"""Exact local, orientation, soft-limit and affine tests before mixed integration."""
from collections import Counter,defaultdict
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from math import prod
from pathlib import Path
import argparse
import json
import sympy as S
H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
X=load("replay-open-derivative-g5-ordinary-vector-hexagons")
G=load("check-open-derivative-g4-ordinary-mixed-pentagons")
Z=S.S.Zero

def reflection(r,num):
    p=r[-1]
    q=tuple(tuple(x-y for x,y in zip(p,u)) for u in reversed(r))
    out=defaultdict(lambda:S.QQ_I.zero)
    for e,c in num:
        a=S.QQ_I.from_sympy(c)*(-1)**sum(e)
        for j,w in X.translated_monomial(e,tuple(-v for v in p)):
            out[j]+=a*w
    return q,{j:S.QQ_I.to_sympy(a) for j,a in out.items() if a}

def verify(raw):
    data,local,counts=G.assemble(raw)
    packet=json.loads(raw.read_bytes())
    observations=defaultdict(lambda:Counter())
    desc=defaultdict(lambda:[0,0,Z,Z])
    geometries=defaultdict(set)
    rows={(ch,j,w,h):vv for ch,j,w,h,_,vv in packet}
    nrev=0
    for ch,j,w,h,_,rs in packet:
        if not rs or h!="barred":continue
        rev={tuple(map(tuple,r)):{tuple(e):S.sympify(c) for e,c in num}
             for r,num in rows[ch,j,w[::-1],h]}
        for r,num in rs:
            q,rn=reflection(tuple(map(tuple,r)),[(tuple(e),S.sympify(c)) for e,c in num])
            assert rn==rev[q],(ch,j,w,q)
            nrev+=1
    nt=0
    for (ch,j,r),terms in sorted(data.items()):
        n=len(r)
        u=tuple(dict.fromkeys(r))
        assert len(u)==n-1 and n in (6,7),r
        doubled=next(a for a,k in Counter(r).items() if k==2)
        terms=[(e,S.sympify(z)) for e,z in terms]
        assert sum(z*prod((-x)**k for x,k in zip(doubled,e)) for e,z in terms)==0,(ch,j,r)
        assert max(sum(e) for e,c in terms)<=2*n-3,(ch,j,r)
        pole=X.combine_local({r:terms},False)[r]
        expected,hat=local[ch,j,r]
        if n==7:assert pole==0 and hat==0,(ch,j,r,pole,hat)
        assert pole==expected,(ch,j,r,pole,expected)
        row=desc[ch,j]
        for i,v in enumerate((1,len(terms),pole,hat)):
            row[i]+=v
        M=S.Matrix([[1]*len(u),*map(list,zip(*u))])
        ker=M.nullspace()
        if ker:
            mode="constant" if any(v.dot(S.Matrix([sum(x*x for x in k) for k in u])) for v in ker) else "homogeneous"
        else:mode="independent"
        nt+=len(terms)
        observations[ch,j][mode]+=1
        geometries[mode].add(u)
    for k,v in local.items():
        if k not in data:assert v==[0,0],(k,v)
    return {"raw_sha256":sha256(raw.read_bytes()).hexdigest(),"ordered_raw_reflections":nrev,
            "doubled_soft_and_uv_tests":len(data),"grouped_numerator_monomials":nt,
            "typed_wick_jobs":len(packet),
            "hat_jobs_resolved_by_degree":sum(s==-1 for *_,s,r in packet),
            "hat_jobs_with_nonzero_wick_assignments":sum(h=="hat" and s>0 for _,_,_,h,s,r in packet),
            "placements":[[ch,j,r,m,str(p),str(h),dict(observations[ch,j])]
                          for (ch,j),(r,m,p,h) in sorted(desc.items())],
            "distinct_affine_shift_sets":{k:len(v) for k,v in sorted(geometries.items())}}

def main():
    p=argparse.ArgumentParser();p.add_argument("raw",type=Path);p.add_argument("dest",type=Path)
    a=p.parse_args()
    obs=verify(a.raw)
    a.dest.write_text(json.dumps(obs,indent=1)+"\n");print(obs,flush=True)
if __name__=="__main__":main()
