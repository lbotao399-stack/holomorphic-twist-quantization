#!/usr/bin/env python3
"""Rank and earlier fixed-color box checks for the intrinsic two-gluino amplitudes."""
import argparse
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sys
import sympy as S

H=Path(__file__).resolve().parent
A=SourceFileLoader("anti_lower",str(H/"check-open-derivative-g4-ordinary-gaugino-antifield-lower.py")).load_module()
R=A.C

def control(path,reference):
    _,data,_=A.assemble(path)
    ref=json.loads(reference.read_text())
    sums=defaultdict(lambda:defaultdict(lambda:S.S.Zero))
    for (slot,rt),row in data.items():
        assert len(rt)==4
        k=str(R.F.scalar_symbol(rt))
        val=R.G.cut(rt,tuple((e,str(z)) for e,z in sorted(row.items())))
        sums[slot.split("-")[-1]][k]+=val
    found={j:{k:str(S.expand(z)) for k,z in sorted(b.items()) if S.expand(z)} for j,b in sums.items()}
    assert found=={j:d["barred_boxes"] for j,d in ref.items()},(found,ref)
    print("Four independently established open-color box coefficients agree:",found,flush=True)

def rank(path):
    r=json.loads(path.read_text())
    assert {w[0] for w in r}=={4}
    maxima={}
    for _,_,_,_,mode,_,a in r:
        if mode!="raw":continue
        for route,columns in a:
            n=len(route)
            for e,h,k,z in columns:
                assert sum(e)+h<=2*n-4,(route,e,h,z)
                maxima[n]=max(maxima.get(n,0),sum(e)+h)
    print("Maximum numerator degree by route count:",maxima,flush=True)

def triangles(path,dest):
    # The native three-route packet has degree at most two. After solving
    # the cut differences, only its first and second transverse moments
    # are needed. This is independent of the finite tensor reducer.
    _,data,_=A.assemble(path)
    allrows=json.loads(dest.read_text())["routes"]
    reduced={(slot,tuple(map(tuple,r))):S.sympify(f) for slot,r,p,f,c in allrows if len(r)==3}
    check={}
    for (slot,r),row in sorted(data.items()):
        if len(r)!=3:continue
        assert r[0]==(0,0,0,0)
        v=S.Matrix.hstack(*[S.Matrix(x) for x in r[1:]])
        g=(v.T*v).inv()
        offset=-v*g*S.Matrix([v[:,j].dot(v[:,j])/2 for j in range(2)])
        transverse=S.eye(4)-v*g*v.T
        cov=-offset.dot(offset)*transverse/2
        result=S.S.Zero
        for e,z in row.items():
            ids=[i for i,m in enumerate(e) for _ in range(m)]
            if not ids:
                moment=S.S.One
            elif len(ids)==1:
                moment=offset[ids[0]]
            else:
                assert len(ids)==2
                i,j=ids
                moment=offset[i]*offset[j]+cov[i,j]
            result+=z*moment
        master=R.F.scalar_symbol(r)
        assert S.expand(reduced[slot,r].coeff(master)-result)==0,(slot,r,master,result)
        check[slot,r]=[str(master),str(S.expand(result))]
    print("Independent maximal triangle checks:",len(check),flush=True)
    return check

def main():
    a=argparse.ArgumentParser()
    a.add_argument("raw",type=Path)
    a.add_argument("dest",type=Path,nargs="?")
    a.add_argument("--g3-reference",type=Path)
    a.add_argument("--workers",type=int,default=8)
    args=a.parse_args()
    if args.g3_reference:
        control(args.raw,args.g3_reference)
    else:
        assert args.dest is not None
        rank(args.raw)
        sys.argv=[sys.argv[0],str(args.raw),str(args.dest),"--workers",str(args.workers)]
        A.main()
        triangles(args.raw,args.dest)

if __name__=="__main__":main()
