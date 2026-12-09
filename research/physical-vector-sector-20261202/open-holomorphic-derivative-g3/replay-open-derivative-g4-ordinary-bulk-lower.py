#!/usr/bin/env python3
"""Lower-valence bulk loops with the full open-color nonlinear tree source."""
from importlib.machinery import SourceFileLoader
from itertools import combinations
from pathlib import Path
from multiprocessing import Pool
import json, argparse
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
A=SourceFileLoader("bulk_ep",str(H/"replay-open-derivative-g4-ordinary-bulk-endpoints.py")).load_module()

def settings(g):
    if g==3:return np.array(A.A.N.G.MOM),np.array(A.A.N.G.POL),A.A.N.G.COLOR
    return A.R.settings(g)

def jobs(g,n):
    p,v,c=settings(g)
    assert n in (2,3) and 2<=n<g
    for spect in combinations(range(1,g),g-n+1):
        active=[j for j in range(g) if j not in spect]
        q=sum(p[j] for j in active)
        bm=np.array((-q,*p[active]))
        tm=(q,*p[list(spect)])
        assert np.array_equal(sum(tm),sum(p))
        for adj in (1,2,3):
            sc=(adj,*tuple(c[j+2] for j in spect))
            bc=(1,1,adj,*tuple(c[j+2] for j in active))
            for ch in ("Euler","rigid"):
                anti=ch=="Euler"
                kinds=("D" if anti else "V",)+("V",)*len(spect)
                ff=("L" if anti else "Vd","L")+("V",)*(n-2)
                ext=tuple((f,i,s) for i,(f,s) in enumerate(zip(ff,"CDEF")))
                def tree(z):
                    vals=A.A.tree(anti,tm,(z,*v[list(spect)]),sc,kinds,len(spect)-1,c[:2])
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
                yield n,ch,"".join(map(str,spect)),(bm,bp,ext,bc,weight)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("g",type=int,choices=(3,4))
    p.add_argument("dest",type=Path)
    p.add_argument("--calibrate",type=Path)
    p.add_argument("--workers",type=int,default=5)
    a=p.parse_args()
    todo=[j for n in (2,3) if n<a.g for j in jobs(a.g,n)]
    print("Bulk setups:",[(n,w,s,x[3][2:],str(x[-1])) for n,w,s,x in todo],flush=True)
    with Pool(a.workers) as pool:rows=list(pool.map(A.compute,todo))
    sums=[S.expand(sum(S.sympify(r["total"][i]) for r in rows)) for i in range(3)]
    if a.calibrate:
        ref=json.loads(a.calibrate.read_text())["two_point"]
        assert sums[0]==S.sympify(ref[0]) and S.expand(sums[1]+sums[2]-S.sympify(ref[1])-S.sympify(ref[2]))==0,(sums,ref)
        print("Earlier two-point bulk amplitude reproduced",flush=True)
    a.dest.write_text(json.dumps(dict(rows=rows,sum=list(map(str,sums))),indent=1)+"\n")
    for r in rows:print(r["spectator"],r["which"],len(r["routes"]),r["total"][0],r["total"][2])
    print("Lower bulk pole/hat",sums[0],sums[2],flush=True)
if __name__=="__main__":main()
