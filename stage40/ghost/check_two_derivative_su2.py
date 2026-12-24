#!/usr/bin/env python3
"""Evaluate open color factors on SU(2) and check external exchange signs."""
from argparse import ArgumentParser
from itertools import product
from math import prod
from pathlib import Path
import json
import sympy as S

def eps(i,j,k):
    return ((j-i)*(k-i)*(k-j))//2

def color_tensor(key):
    f,d=json.loads(key)
    names=set(x for row in f+d for x in row)
    assert all(len(row)==3 for row in f) and all(len(row)==2 for row in d)
    n=sorted(names-set('ABCDEF'))
    for c in product(range(1,4),repeat=6):
        fixed=dict(zip('ABCDEF',c))
        vals=[]
        for internal in product(range(1,4),repeat=len(n)):
            ix=fixed|dict(zip(n,internal))
            vals.append(prod(eps(*(ix[t] for t in row)) for row in f)*prod(int(ix[x]==ix[y]) for x,y in d))
        yield c,sum(vals)

def swap(c,i,j):
    x=list(c);x[i],x[j]=x[j],x[i];return tuple(x)
def main():
    p=ArgumentParser(description=__doc__)
    for n in ('summed','output'):p.add_argument(n,type=Path)
    a=p.parse_args()
    d=json.loads(a.summed.read_text())
    total={c:[S.S.Zero,S.S.Zero] for c in product(range(1,4),repeat=6)}
    for key,z in d['physical_projected_sum'].items():
        q=list(map(S.sympify,z))
        for c,v in color_tensor(key):
            if v:
                for j in range(2):total[c][j]+=v*q[j]
    for c,v in total.items():total[c]=list(map(S.expand,v))
    spin={S.Symbol(f'Lb{i}_{j}'):S.Symbol(f'Lb{1-i}_{j}') for i in (0,1) for j in (0,1)}
    polar={S.Symbol(f'Vp{i}_{j}'):S.Symbol(f'Vp{5-i}_{j}') for i in (2,3) for j in (0,1)}
    for c,row in total.items():
        for j,q in enumerate(row):
            assert S.expand(q+total[swap(c,2,3)][j].xreplace(spin))==0,(c,j,'fermion')
            assert S.expand(q-total[swap(c,4,5)][j].xreplace(polar))==0,(c,j,'vector')
    out={'scope':'SU(2) external-color evaluation of the bare projected cuts, not counterterm matching.',
        'number_of_colors':len(total),'fermion_and_vector_exchange_checks':4*len(total),
        'nonzero_poles':sum(q[0]!=0 for q in total.values()),
        'nonzero_finite':sum(q[1]!=0 for q in total.values()),
        'nonzero_rows':[[c,list(map(str,q))] for c,q in sorted(total.items()) if any(q)]}
    a.output.write_text(json.dumps(out,indent=2)+'\n')
    print({k:v for k,v in out.items() if k!='nonzero_rows'},flush=True)
if __name__=='__main__':
    main()
