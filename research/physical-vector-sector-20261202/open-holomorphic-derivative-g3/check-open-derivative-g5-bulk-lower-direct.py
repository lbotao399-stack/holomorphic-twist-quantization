#!/usr/bin/env python3
"""Check the original bubble and triangle bulk numerators by direct integration."""
from argparse import ArgumentParser
from collections import Counter
from importlib.machinery import SourceFileLoader
from itertools import combinations
from pathlib import Path
from hashlib import sha256
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
D=load("check-open-derivative-g5-outgoing-low-direct")
F=load("combine-open-derivative-g5-gluino-pair-and-previous-linear")
Q=load("summarize-open-derivative-g5-nonlinear-triples")
P,T=D.P,D.T

def main():
    p=ArgumentParser()
    for n in ("input","dest"):p.add_argument(n,type=Path)
    p.add_argument("--orders",type=int,nargs="+",default=(24,48,88))
    a=p.parse_args()
    body=a.input.read_bytes()
    data=json.loads(body)
    pole,bar,hat=map(S.sympify,data["sum"])
    log=S.Symbol("log_mu2")
    assert bar.coeff(log)==pole
    groups=data["rows"]
    cert=[]
    reps={}
    numer=[]
    for x in groups:
        check=Counter()
        rows=[]
        for r,p,b,h,c,n in x["routes"]:
            r=tuple(map(tuple,r))
            p,b,h=map(S.sympify,(p,b,h))
            if c is not None:check[len(set(r))]+=1
            for rr in combinations(sorted(set(r)),3):reps[T.label(rr)]=rr
            rows.append((r,p,b.subs(log,0),{tuple(e):S.sympify(z) for e,z in n}))
        numer.extend(rows)
        a0,b0,h0=map(S.sympify,x["total"])
        f=S.expand(b0.subs(log,0)+h0)
        cert.append(dict(valence=x["bulk_valence"],channel=x["which"],spectators=x["spectator"],
                         pole=str(-a0/4),hat=str(-h0/4),finite_at_unit_scale=str(Q.evaluate(f,reps,32)),
                         routes=len(rows),triangle_cut_checks=check[3]))
    checks=[]
    for n in a.orders:
        direct=[]
        errp,errf=0,0
        for r,p,b,terms in numer:
            u=D.sumc([complex(b.subs(dict.fromkeys(b.free_symbols,0))),
               *(complex(b.coeff(s))*P.scalar(reps[s.name],max(60,n)) for s in b.free_symbols)])
            d,f=D.integrate(r,terms,n)
            errp=max(errp,abs(d-complex(p)))
            errf=max(errf,abs(f-u))
            direct.append(f)
        total=Q.evaluate(S.expand(bar.subs(log,0)+hat),reps,max(32,n))
        v=-(D.sumc(direct)+complex(hat))/4
        checks.append(dict(order=n,max_pole_error=errp,max_finite_error=errf,literal_direct=str(v),
                           literal_reduced=str(total),absolute_difference=abs(v-total)))
        print(checks[-1],flush=True)
    assert checks[-1]["max_pole_error"]<1e-11 and checks[-1]["absolute_difference"]<3e-7
    result=dict(sha256=sha256(body).hexdigest(),packets=cert,route_count=len(numer),
                literal_pole=str(-pole/4),literal_explicit_hat_finite=str(-hat/4),
                literal_total_mu2_1=checks[-1]["literal_reduced"],direct_checks=checks,
                signed_exact_mu2_1_including_hat=F.export(S.expand(bar.subs(log,0)+hat),reps))
    a.dest.write_text(json.dumps(result,indent=1)+"\n")
    print(result["literal_pole"],result["literal_explicit_hat_finite"],result["literal_total_mu2_1"],flush=True)

if __name__=="__main__":main()
