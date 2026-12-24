#!/usr/bin/env python3
"""Pure-vector primitive pentagon: exact leading barred and evanescent numerators."""
from importlib.machinery import SourceFileLoader
from itertools import permutations,product
from math import prod,factorial
from pathlib import Path
import json
import numpy as np
import sympy as S
d=Path(__file__).resolve().parent
O=SourceFileLoader("ordered_vector",str(d/"ordered-bb-vector-cycle.py")).load_module()
Z=(0,)*5
E=tuple(tuple(int(i==j) for i in range(5)) for j in range(5))
PERMS=tuple(permutations(range(3)))

def parity(a,b,c):
    return (b-a)*(c-a)*(c-b)//2

def local_rules():
    # The hat entries of the cubic rule are a metric or a single loop
    # component evaluated on a unit vector in the extra subspace.
    # With both source endpoints barred, each hat chain is terminated by
    # two loop momenta and there is no independent trace over hat indices.
    slope=(1,-1,0)
    test=(1,-2,3,4,5)
    terms=O.C.W.g3.terms
    for mu in product(range(5),range(5),range(4)):
        want=0j
        for a,b,c in PERMS:
            if mu[a]==mu[c]:want+=-1j*parity(a,b,c)*slope[a]*test[mu[b]]
        have=0j
        for t in terms:
            for slots in PERMS:
                ix=tuple(mu[k] for k in slots)
                if [x==4 for x in ix]!=[s.hat for s in t.slots]:continue
                bar=tuple(x for x in ix if x<4)
                if t.mom_slots:
                    have+=parity(*slots)*slope[slots[0]]*sum(
                        t.tensor[bar+(j,)]*test[j] for j in range(4))
                else:
                    have+=parity(*slots)*slope[slots[0]]*t.tensor[bar]*test[4]
        assert have==want,(mu,want,have)
    print("100 component tests against the unsummed four BMHV cubic rules",flush=True)

def cubic(V):
    data={k:np.zeros((5,5),complex) for k in E}
    slope=(1,-1,0)
    for i,j,k in product(range(5),range(5),range(4)):
        if V[k]==0:continue
        mu=i,j,k
        for a,b,c in PERMS:
            if mu[a]==mu[c]:
                data[E[mu[b]]][i,j]+=-1j*parity(a,b,c)*slope[a]*V[k]
    return {k:v for k,v in data.items() if np.any(v)}

def numerator(pol,perm):
    source=np.pad(O.M.f_part()[0].tensor,((0,1),(0,1)))
    left={E[j]:-source[:,j] for j in range(4)}
    for j in perm:left=O.matprod(left,cubic(pol[j]))
    return O.matprod(left,{E[j]:source[:,j] for j in range(4)})

def averages(nums):
    pole=fin=0
    for e,z in nums.items():
        if not z:continue
        assert sum(e)==6 and e[-1]%2==0,e
        if any(j%2 for j in e):continue
        h=e[-1]//2
        v=O.L.num(z)*prod(S.rf(S.Rational(1,2),j//2) for j in e[:4])/24
        if h:fin-=v*factorial(h-1)
        else:pole+=v
    return S.expand(pole),S.expand(fin)

def basis_check():
    eye=np.eye(4,dtype=int)
    matrix=[]
    for ix in product(range(4),repeat=4):
        barred,hat=averages(numerator(tuple(eye[i] for i in ix),(0,1,2,3)))
        assert 4*hat+barred==0,(ix,barred,hat)
        if barred:matrix.append([ix,str(barred)])
    (d/"out/bb-g4-vector-pentagon-leading-basis.json").write_text(
        json.dumps({"polarization_basis_size":256,"nonzero_barred_poles":matrix,
                    "ratio_evanescent_finite_to_barred_pole":"-1/4"},indent=1)+"\n")
    print("256 polarization-basis components verify four times the evanescent finite plus the barred pole is zero.",flush=True)

def main():
    local_rules()
    basis_check()
    mom=np.array(((1,0,2,0),(0,1,0,1),(1,-1,1,0),(0,1,0,2)))
    pol=(O.M.QV_bar_spinor()[:,2],np.array((1,0,0,1)),
         np.array((0,1,1,-1)),np.array((0,0,1,1)))
    perms=tuple(permutations(range(4)))
    data={p:numerator(pol,p) for p in perms}
    vals={p:averages(data[p]) for p in perms}
    print("External slots: barred gluino (dot 1), vector, vector, vector",flush=True)
    obs=[]
    for j,g in enumerate(O.C.PROBES[4]):
        for perm,_,raw in O.internal(mom,pol,g):
            weight=O.color(tuple(g[k] for k in perm))
            bar={e[:4]:O.L.num(z)*weight for e,z in data[perm].items() if e[4]==0 and z}
            expected={e:S.sympify(z) for e,z in raw if sum(e)==6}
            assert bar==expected,(g,perm,bar,expected)
        out=[S.expand(sum(O.color(tuple(g[k] for k in p))*vals[p][j]
                         for p in perms)) for j in (0,1)]
        print(g,"barred pole",out[0],"evanescent finite",out[1],flush=True)
        obs.append(out)
    assert [t[0] for t in obs]==[-S.Rational(11,3),S.Rational(11,6),S.Rational(11,6)]
    table=O.C.tests()[4]*S.Matrix(obs)
    print("Adjoint trace words 0123, 0132, 0213 [barred pole, evanescent finite]:",table,flush=True)

if __name__=="__main__":
    main()
