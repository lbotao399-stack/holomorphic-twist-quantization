#!/usr/bin/env python3
"""Compress the SU(2) rank-seven color probes for an antisymmetric source."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from itertools import product
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
B=SourceFileLoader("build",str(H/"build-open-derivative-su2-color-tensor-basis.py")).load_module()

def eps(x,y,z):
    return (y-x)*(z-x)*(z-y)//2

def columns(layout,colors):
    c=np.array(colors,dtype=np.int64).T
    out=[]
    for f,p in layout:
        v=np.ones(len(colors),dtype=np.int64)
        if f:v*=eps(*(c[i] for i in f))
        for i,j in p:v*=c[i]==c[j]
        out.append(v)
    return np.array(out,dtype=np.int64).T

def main():
    p=ArgumentParser()
    p.add_argument("basis",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--marked",type=Path,help="Independently test source antisymmetry on every available word vector")
    a=p.parse_args()
    data=json.loads(a.basis.read_text())
    k=(3,1,2,3,1,2) # adjoint bracket color, followed by the five exterior colors
    z=[k,*[x for x in product((1,2,3),repeat=6) if x!=k]]
    six=columns(data["6"]["basis"],z)
    r=B.select_iter(six)
    assert len(r)==15 and r[0]==0
    M=S.Matrix(six[r,:].tolist());inv=M.inv()
    assert abs(M.det())==1
    cyc=((2,3),(3,1),(1,2))
    probes=[(*cyc[z[i][0]-1],*z[i][1:]) for i in r]
    assert probes[0]==(1,2,1,2,3,1,2)
    zz=list(product((1,2,3),repeat=7))
    V=columns(data["7"]["basis"],zz)
    address={w:i for i,w in enumerate(zz)}
    vv=V-V[[address[(w[1],w[0],*w[2:])] for w in zz],:]
    idx={w:i for i,w in enumerate(z)}
    pull=np.zeros((len(zz),15),dtype=np.int64)
    for i,(x,y,*legs) in enumerate(zz):
        for h in (1,2,3):
            pull[i]+=eps(x,y,h)*six[idx[h,*legs]]
    mi=np.array(inv.tolist(),dtype=np.int64)
    assert np.array_equal(pull@mi@vv[[address[i] for i in probes],:],vv)
    # Dimension checked both algebraically and at all component values.
    assert len(B.select_iter(vv.T))==15
    out={"source":"antisymmetric two-input adjoint color tensor",
         "rank7_antisymmetric_dimension":15,"adjoint_rank6_probes":[z[i] for i in r],
         "physical_rank7_probes":probes,"projection_matrix":[list(map(int,row)) for row in M.tolist()],
         "inverse":[list(map(int,row)) for row in inv.tolist()],
         "rank6_basis":data["6"]["basis"],
         "full_rank7_tensor_component_checks":int(vv.size)}
    if a.marked:
        x=json.loads(a.marked.read_text())
        assert x["probes"]==data["7"]["probes"]
        basis7=S.Matrix([[S.sympify(y) for y in row] for row in data["7"]["inverse"]])
        antisym_index=[address[(w[1],w[0],*w[2:])] for w in zz]
        sym=V+V[antisym_index]
        checks=0
        def integers(v):
            d=S.ilcm(*[y.q for y in v],1)
            q=[int(z*d) for z in v]
            assert len(q)*max(map(abs,q),default=0)*2<2**62
            return np.array(q,dtype=np.int64)
        for word,vals,_ in x["rows"]:
            coeff=basis7*S.Matrix([S.sympify(y) for y in vals])
            assert not any(np.any(sym@integers(v)) for v in (S.re(coeff),S.im(coeff))),word
            checks+=len(zz)
        out["checked_marked_words"]=len(x["rows"])
        out["exact_marked_antisymmetry_components"]=checks
    a.out.write_text(json.dumps(out,indent=1)+'\n')
    print({k:v for k,v in out.items() if not isinstance(v,list)},flush=True)
if __name__=="__main__":main()
