#!/usr/bin/env python3
"""Evaluate an exact outgoing packet at unit renormalization scale."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from itertools import combinations
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
N=load("summarize-open-derivative-g5-nonlinear-triples")
T=load("check-open-derivative-g5-transfer-master-labels")

def main():
    p=ArgumentParser()
    for n in ("packet","dest"):p.add_argument(n,type=Path)
    a=p.parse_args()
    d=json.loads(a.packet.read_text())
    rs={}
    for r,*_ in d["rows"]:
        for m in (3,4):
            for z in combinations(sorted(set(map(tuple,r))),m):
                rs[T.label(z)]=z
    e,h,pole=[S.sympify(d["literal_"+k]) for k in ("barred_finite","explicit_hat_finite","pole")]
    log=S.Symbol("log_mu2")
    assert S.expand(e).coeff(log)==pole
    assert sum(S.sympify(row[1]) for row in d["rows"])*-S.Rational(1,4)==pole
    assert sum(S.sympify(row[3]) for row in d["rows"])*-S.Rational(1,4)==h
    data=S.expand(e.subs(log,0)+h)
    labels=T.census(T.PRIMARY)["scalar_labels"]
    assert not {s.name for s in data.free_symbols}&(set(labels[3]["true_only"])|set(labels[4]["true_only"]))
    nums=[[k,str(N.evaluate(-4*data,rs,k))] for k in (20,26,32)]
    assert abs(complex(nums[-1][1])-complex(nums[-2][1]))<1e-8
    result=dict(family=d["family"],candidate_live_words=d["candidate_live_words"],
                route_count=d["route_count"],scope=d["coverage"],
                pole=str(pole),explicit_hat_finite=str(h),literal_finite_mu2_1=nums,
                signed_exact_mu2_1_including_hat=N.F.export(-4*data,rs))
    a.dest.write_text(json.dumps(result,indent=1)+"\n")
    print(d["family"],str(pole),str(h),nums,flush=True)

if __name__=="__main__":main()
