#!/usr/bin/env python3
"""Exact open-color probes for invariant two-input SU(2) amplitudes."""
from argparse import ArgumentParser
from itertools import combinations, product
from pathlib import Path
import json
import numpy as np
import sympy as S

MOD=101
TARGETS={4:3,5:6,6:15,7:36}

def pairings(t):
    if not t:
        yield ()
        return
    i,*rest=t
    for j in rest:
        for p in pairings(tuple(k for k in rest if j!=k)):
            yield ((i,j),*p)

def descriptors(n):
    i=tuple(range(n))
    return [(t,p) for t in (combinations(i,3) if n%2 else [()])
            for p in pairings(tuple(j for j in i if j not in t))]

def repdim(n):
    levels={0:1}
    for _ in range(n):
        new=[0]*(n+1)
        for j,v in levels.items():
            states=(1,) if not j else (j-1,j,j+1)
            for x in states:new[x]+=v
        levels={j:v for j,v in enumerate(new) if v}
    return levels[0]

def select_iter(vectors):
    known={}
    ret=[]
    for i,row in enumerate(vectors):
        z=row.copy().astype(np.int64)%MOD
        for k,x in known.items():
            z=(z-z[k]*x)%MOD
        inds=np.flatnonzero(z)
        if len(inds):
            k=int(inds[0])
            known[k]=z*pow(int(z[k]),-1,MOD)%MOD
            ret.append(i)
    return ret

def main():
    p=ArgumentParser()
    p.add_argument('output',type=Path)
    args=p.parse_args()
    results={}
    for n,d in TARGETS.items():
        # Include the already computed projections when their row is independent.
        pref={4:(1,2,1,2),5:(1,2,3,3,3),6:(1,2,1,2,3,3),7:(1,2,1,2,3,1,2)}[n]
        colors=[pref,*[x for x in product((1,2,3),repeat=n) if x!=pref]]
        data=descriptors(n)
        C=np.array(colors)
        V=np.ones((len(colors),len(data)),dtype=np.int64)
        for k,(t,pairs) in enumerate(data):
            if t:
                a,b,c=(C[:,j] for j in t)
                V[:,k]*=(b-a)*(c-a)*(c-b)//2
            for i,j in pairs:V[:,k]*=C[:,i]==C[:,j]
        cols=select_iter(V.T);rows=select_iter(V[:,cols])
        assert len(cols)==len(rows)==d==repdim(n)
        M=S.Matrix(V[np.ix_(rows,cols)].tolist())
        inv=M.inv()
        assert M*inv==inv*M==S.eye(d)
        # Representation multiplicity gives an upper bound for this invariant
        # column space, and the nonzero minor gives the matching lower bound.
        assert abs(M.det())==1 and all(z.is_Integer for z in inv)
        A=np.array(inv.tolist(),dtype=np.int64)
        assert np.array_equal(V[:,cols]@A@V[rows,:],V)
        old_functional=sum(V[j,cols] for j,t in enumerate(colors)
                           if (t[:5]==pref[:5] if n in (6,7) else t==pref))
        if n==6:
            assert np.array_equal(old_functional,V[0,cols])
        if n==7:
            j=colors.index((*pref[:5],2,1))
            assert np.array_equal(old_functional,V[0,cols]+V[j,cols])
            assert S.Matrix([list(V[0,cols]),list(V[j,cols])]).rank()==2
        results[str(n)]={"invariant_dimension":d,"all_delta_epsilon_candidates":len(data),
                         "basis":[data[j] for j in cols],"probes":[colors[i] for i in rows],
                         "projection_matrix":M.tolist(),"inverse":[[str(z) for z in row] for row in inv.tolist()],
                         "determinant":str(M.det()),"exact_interpolation_checks":int(V.size),
                         "legacy_color_sum_in_probe_coordinates":list(map(int,old_functional@A))}
    for n,o in results.items():
        print(n,o['invariant_dimension'],o['determinant'],flush=True)
    # Convert the integral basis matrix, keeping the exact rational inverse.
    for o in results.values():
        o['projection_matrix']=[[int(v) for v in row] for row in o['projection_matrix']]
    args.output.write_text(json.dumps(results,separators=(',',':'))+'\n')

if __name__=="__main__":main()
