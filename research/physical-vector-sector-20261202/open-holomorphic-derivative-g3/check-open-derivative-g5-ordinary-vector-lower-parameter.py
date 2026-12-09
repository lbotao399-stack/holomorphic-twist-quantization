#!/usr/bin/env python3
"""Independently integrate two grouped lower-route numerators on a simplex."""
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
import argparse
import json
import sympy as S
H=Path(__file__).resolve().parent
def load(n):
    return SourceFileLoader(n, str(H/(n+".py"))).load_module()
R=load("reduce-open-derivative-g5-ordinary-vector-lower")
P=load("check-open-derivative-g5-ordinary-vector-pentagon-parameter")

def check(r,num,p,f,masters,orders):
    pp,ff=S.sympify(p),S.expand(S.sympify(f))
    mu=S.Symbol("log_mu2")
    assert ff.coeff(mu)==pp
    num={e:complex(t) for e,t in num}
    const=complex(ff.subs({q:0 for q in ff.free_symbols}))
    coeff={q:complex(ff.coeff(q)) for q in ff.free_symbols if q!=mu}
    reps={q:tuple(map(tuple,masters[q.name])) for q in coeff}
    checks=[]
    for n in orders:
        po,fe=P.simplex(r,num,n)
        ma=const+sum(c*P.scalar(reps[q],max(n,17)) for q,c in coeff.items())
        checks.append({"order":n,"direct":str(fe),"reduced":str(ma),
                       "pole_error":abs(po-complex(pp)),"finite_error":abs(fe-ma)})
    return {"route":r,"numerator_monomials":len(num),"pole":p,"masters":len(coeff),"checks":checks}

def main():
    p=argparse.ArgumentParser()
    for name in ("raw","journal","dest"):p.add_argument(name,type=Path)
    p.add_argument("--orders",type=int,nargs="+",default=[10,16,22,27])
    a=p.parse_args()
    data=a.raw.read_bytes()
    h0=sha256(data).hexdigest()
    source,_,_=R.source_groups(json.loads(data))
    rows={}
    for line in a.journal.read_text().splitlines():
        h,r,po,fi,m,_=json.loads(line)
        assert h==h0
        rows[tuple(map(tuple,r))]=(po,fi,m)
    out=[]
    for size in [4,5]:
        active=[(r,v) for r,v in sorted(rows.items()) if len(r)==size and S.sympify(v[0]).has(S.I)]
        r,v=active[len(active)//3]
        row=check(r,source[r],*v,a.orders)
        print(row,flush=True)
        assert row["masters"] and row["checks"][-1]["finite_error"]<2e-7
        assert row["checks"][-1]["pole_error"]<1e-10
        out.append(row)
    a.dest.write_text(json.dumps({"raw_sha256":h0,"samples":out},indent=1)+"\n")
if __name__=="__main__":main()
