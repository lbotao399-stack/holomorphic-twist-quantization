#!/usr/bin/env python3
"""Combine only the computed ordinary vector and upper mixed incoming families."""
import argparse
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S
H=Path(__file__).resolve().parent
C=SourceFileLoader("vector_receipt",str(H/"combine-open-derivative-g5-ordinary-vector.py")).load_module()

def stats(j):
    return {k:len(v) for k,v in j.items()}

def main():
    ap=argparse.ArgumentParser()
    for n in ("vector","mixed","audit","dest"):ap.add_argument(n,type=Path)
    a=ap.parse_args()
    vector,vs=C.load(a.vector)
    mixed,ms=C.load(a.mixed)
    audit,_=C.load(a.audit)
    assert audit["finished"] and audit["grouped_pinches_sha256"]==mixed["input_sha256"]
    assert audit["checked_channel_coefficients"]=={
        ch:row["reduced_groups"] for ch,row in mixed["channels"].items()}
    channels=mixed["channels"]
    assert set(channels)=={"antighost","vector-antifield"}
    finite=0
    reps={}
    summaries={}
    for ch,row in channels.items():
        p,f=map(S.sympify,(row["pole"],row["barred_finite"]))
        assert p==f.coeff(C.MU)==0
        rat,logs,bins=C.split(f)
        summaries[ch]=stats(bins)
        for k,r in row["masters"].items():
            assert C.scalar_label(r)==k
        reps.update(row["masters"])
        finite+=f
    mixedfinite=S.expand(finite)
    mixrat,mixlogs,mixbins=C.split(mixedfinite)
    reps.update(vector["scalar_master_representatives"])
    vfinite=S.sympify(vector["signed_rational_with_explicit_hat"])
    vfinite+=sum(S.log(int(k))*S.sympify(c) for k,c in vector["bubble_log_coefficients"].items())
    for key in ("box","triangle"):
        vfinite+=sum(S.Symbol(k)*S.sympify(c) for k,c in vector[key+"_coefficients"].items())
    rat,logs,bins=C.split(vfinite+mixedfinite)
    def string(v):return {k:str(c) for k,c in sorted(v.items()) if c}
    cancellation={}
    for k in ("box","triangle"):
        x=set(vector[k+"_coefficients"])
        y=set(mixbins[k])
        cancellation[k]={"pure_vector":len(x),"upper_mixed":len(y),"shared":len(x&y),
                         "removed":sorted((x|y)-set(bins[k])),"surviving":len(bins[k])}
    out={"vector_sha256":vs,"mixed_sha256":ms,"scope":"Linear ordinary pure-vector and upper mixed only",
         "signed_pole":vector["signed_pole"],"signed_scale_log":vector["signed_scale_log"],
         "signed_explicit_hat_finite":vector["signed_explicit_hat_finite"],
         "signed_rational_with_explicit_hat":str(rat),"bubble_log_coefficients":string(logs),
         "box_coefficients":string(bins["box"]),"triangle_coefficients":string(bins["triangle"]),
         "scalar_master_representatives":{k:reps[k] for k in sorted(set(bins["box"])|set(bins["triangle"]))},
         "upper_mixed_master_counts":summaries,"cancellation":cancellation,
         "upper_mixed_signed_rational":str(mixrat),"upper_mixed_bubble_logs":string(mixlogs)}
    a.dest.write_text(json.dumps(out,separators=(",",":"))+"\n")
    print(summaries,cancellation,flush=True)
if __name__=="__main__":main()
