#!/usr/bin/env python3
"""Verify the complete four-field bulk subtotal and representative original loops."""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import combinations
from pathlib import Path
from hashlib import sha256
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
D=load("check-open-derivative-g5-outgoing-low-direct")
T=D.T
R=load("finite-ordinary-simplex-sector")
F=load("combine-open-derivative-g5-gluino-pair-and-previous-linear")

@lru_cache(None)
def scalar(route,n):
    return R.rule(D.P,route,{(0,0,0,0):1.0},n,radial=True)[1]
def reduce_numeric(expr,reps,n):
    return D.sumc([complex(expr.subs(dict.fromkeys(expr.free_symbols,0))),
                  *(complex(expr.coeff(s))*scalar(reps[s.name],n) for s in sorted(expr.free_symbols,key=str))])

def main():
    p=ArgumentParser()
    for n in ("input","dest"):p.add_argument(n,type=Path)
    p.add_argument("--orders",nargs="+",type=int,default=(16,24,32))
    q=p.parse_args()
    data=q.input.read_bytes();x=json.loads(data)
    assert len(x["rows"])==8 and {(r["which"],r["spectator"]) for r in x["rows"]}=={(a,b) for a in ("Euler","rigid") for b in ("12","14","23","24")}
    pole,bar,hat=map(S.sympify,x["sum"])
    assert pole==hat==0
    mu=S.Symbol("log_mu2")
    assert bar.coeff(mu)==0
    cuts=Counter(); reps={}; samples=[]
    for r in x["rows"]:
        best={}
        for rt,p,f,h,c,terms in r["routes"]:
            assert S.sympify(p)==S.sympify(h)==0
            rt=tuple(map(tuple,rt)); u=tuple(sorted(set(rt))); m=len(u)
            assert m in (3,4) and c is not None
            cuts[r["which"],m]+=1
            for n in (3,4):
                for v in combinations(u,n):reps[T.label(v)]=v
            f=S.sympify(f)
            assert f.coeff(mu)==0
            key=(len(terms),rt)
            if f and (m not in best or key<best[m][0]):
                best[m]=(key,rt,f,{tuple(e):S.sympify(z) for e,z in terms})
        assert set(best)=={3,4},r
        for m,(_,rt,f,terms) in sorted(best.items()):
            samples.append((r["which"],r["spectator"],rt,f,terms))
    assert len(samples)==16 and sum(cuts.values())==160
    true={k for n,q0 in T.census(T.PRIMARY)["scalar_labels"].items() for k in q0["true_only"]}
    assert not true&{z.name for z in bar.free_symbols}
    R.library()
    numbers=[]; checks=[]
    for n in q.orders:
        total=-reduce_numeric(bar,reps,n)/4
        e=[]
        for ch,slot,rt,f,poly in samples:
            exact=reduce_numeric(f,reps,n)
            pp,v=D.integrate(rt,poly,n)
            e.append(dict(channel=ch,spectators=slot,denominators=len(rt),distinct=len(set(rt)),
                          direct_diff=abs(v-exact),UV_error=abs(pp),routing=rt))
        check=dict(order=n,max_direct_error=max(z["direct_diff"] for z in e),
                   max_pole_error=max(z["UV_error"] for z in e))
        numbers.append((n,str(total)));checks.append(check)
        print(check,numbers[-1][1],flush=True)
    assert checks[-1]['max_direct_error']<2e-6 and checks[-1]['max_pole_error']<1e-11,checks[-1]
    assert abs(complex(numbers[-1][1])-complex(numbers[-2][1]))<2e-7
    q.dest.write_text(json.dumps(dict(source_sha256=sha256(data).hexdigest(),route_count=160,
        exact_cut_checks=[[ch,n,z] for (ch,n),z in sorted(cuts.items())],literal_pole="0",literal_explicit_hat_finite="0",
        literal_finite_mu2_1=numbers,checks=checks,final_checks=e,
        signed_exact_mu2_1_including_hat=F.export(bar,reps)),indent=1)+"\n")

if __name__=="__main__":main()
