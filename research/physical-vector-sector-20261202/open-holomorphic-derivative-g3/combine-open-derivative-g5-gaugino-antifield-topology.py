#!/usr/bin/env python3
"""Exact common scalar basis of the three ordinary antifield packets of a topology."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from math import fsum
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
C=load('combine-open-derivative-g5-ordinary-vector')
X=load('combine-open-derivative-g5-gluino-pair-and-previous-linear')
Q=load('check-open-derivative-g5-ordinary-vector-pentagon-parameter')

def plus(seq):
    q=list(seq)
    return complex(fsum(v.real for v in q),fsum(v.imag for v in q))

def main():
    ap=ArgumentParser()
    for f in ('rigid_plus','rigid_minus','source_minus','dest'):ap.add_argument(f,type=Path)
    ap.add_argument("--propagators",type=int,choices=(3,4),default=3)
    a=ap.parse_args()
    raw=[p.read_bytes() for p in (a.rigid_plus,a.rigid_minus,a.source_minus)]
    records=list(map(json.loads,raw))
    names=['rigid-plus','rigid-minus','source-minus']
    by_name={}
    reps={}
    counts=(8,8,8) if a.propagators==3 else (21,21,8)
    for ch,d,count in zip(names,records,counts):
        assert d['channel']==ch and d['propagators']==a.propagators and d['typed_jobs']==count
        assert d['total']['direct'][-1][2]<1e-12
        vals=[]
        for _,expr,rep in d['dim_reduced_rows']:
            f=S.sympify(expr)
            assert f.coeff(C.MU)==0 and set(rep)=={t.name for t in f.free_symbols}
            for k,r in rep.items():assert C.scalar_label(r)==k
            reps.update(rep)
            vals.append(f)
        by_name[ch]=S.expand(sum(vals))
    total=S.expand(sum(by_name.values()))
    result=X.export(total,reps)
    if a.propagators==3:assert not result['box_coefficients']
    live={z.name for z in total.free_symbols}
    cancellations=set.union(*({z.name for z in v.free_symbols} for v in by_name.values()))-live
    v0=complex(total.subs(dict.fromkeys(total.free_symbols,0)))
    direct=[plus(complex(q['total']['direct'][i][1]) for q in records) for i in range(3)]
    v=-plus([v0,*[complex(total.coeff(s))*Q.scalar(tuple(map(tuple,reps[s.name])),29)
                 for s in sorted(total.free_symbols,key=str)]])/4
    assert abs(direct[-1]-v)<1e-11
    out={'sha256':dict(zip(names,[sha256(b).hexdigest() for b in raw])),
         'signed_exact_combined':{'signed_pole':'0','signed_explicit_hat_finite':'0',**result},
         'literally_normalized_common_basis_value':str(v),'direct_sum_at_orders_12_18_24':list(map(str,direct)),
         'independent_difference':abs(direct[-1]-v),'vanishing_master_labels':sorted(cancellations)}
    a.dest.write_text(json.dumps(out,indent=2)+'\n')
    print(v,direct,abs(direct[-1]-v),len(live),len(cancellations),flush=True)

if __name__=='__main__':main()
