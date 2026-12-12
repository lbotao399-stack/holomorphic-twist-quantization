#!/usr/bin/env python3
"""Track exact full-transfer coefficients as independent Ward packets are added."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
T=load("check-open-derivative-g5-transfer-master-labels")

def main():
    a=ArgumentParser()
    for n in ("linear","partial","dest"):a.add_argument(n,type=Path)
    p=a.parse_args()
    d=json.loads(p.linear.read_text())["sum_of_four"]
    f=json.loads(p.partial.read_text())["signed_exact_mu2_1_including_hat"]
    c=T.census(T.PRIMARY)["scalar_labels"]
    totals={}
    for N,k in ((4,"box"),(3,"triangle")):
        key=k+"_coefficients"
        v,w=[{x:S.sympify(z) for x,z in t[key].items()} for t in (d,f)]
        parsed={x for x in set(v)|set(w) if "30" in x.split("_")[1:]}
        sets={mark:set(c[N][mark]) for mark in ("true_only","proper_only","ambiguous")}
        assert parsed<=set().union(*sets.values()) and not sets["ambiguous"]
        vals={}
        for mark,keys in sets.items():
            seen=sorted(keys&parsed)
            old={x:v.get(x,S.S.Zero) for x in seen}
            new={x:w.get(x,S.S.Zero) for x in seen}
            vals[mark]={
                "original_live":sum(z!=0 for z in old.values()),
                "partial_live":sum(z!=0 for z in new.values()),
                "canceled":[x for x in seen if old[x] and not new[x]],
                "introduced":[x for x in seen if new[x] and not old[x]],
                "changed_with_both_nonzero":[x for x in seen if old[x] and new[x] and old[x]!=new[x]],
                "literal_partial_coefficients":{x:str(S.expand(-new[x]/4)) for x in seen if new[x]}}
        totals[k]=vals
        print(k,{x:{y:len(z) if not isinstance(z,int) else z for y,z in s.items()} for x,s in vals.items()})
    p.dest.write_text(json.dumps(totals,indent=1)+"\n")

if __name__=="__main__":main()
