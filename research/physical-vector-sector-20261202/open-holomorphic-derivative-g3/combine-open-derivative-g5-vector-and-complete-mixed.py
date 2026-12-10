#!/usr/bin/env python3
"""Combine the computed fixed-probe pure-vector and both mixed linear replacements."""
import argparse,json
from collections import Counter
from importlib.machinery import SourceFileLoader
from pathlib import Path
from math import fsum
from multiprocessing import Pool
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
C=load("combine-open-derivative-g5-ordinary-vector")
P=load("check-open-derivative-g5-ordinary-vector-pentagon-parameter")

def strings(d):
    return {str(k):str(v) for k,v in sorted(d.items(),key=lambda x:str(x[0])) if v}

def master_terms(e):
    return {k.name for k in e.free_symbols if k!=C.MU}

def split(e,reps):
    r,logs,bins=C.split(e)
    return {"signed_rational_with_explicit_hat":str(r),"bubble_log_coefficients":strings(logs),
            **{kind+"_coefficients":strings(tab) for kind,tab in bins.items()},
            "scalar_master_representatives":{k:reps[k] for k in sorted(master_terms(e))}}

def info(e):
    return Counter(k.split("_")[0] for k in master_terms(e))

def read_mixed(path,audit):
    d,h=C.load(path)
    j,jh=C.load(audit)
    assert d["input_sha256"]==j["grouped_pinches_sha256"] and j["finished"]
    assert j["checked_channel_coefficients"]=={k:x["reduced_groups"] for k,x in d["channels"].items()}
    data={}
    reps={}
    for ch,x in d["channels"].items():
        e=S.sympify(x["barred_finite"])
        assert e.coeff(C.MU)==S.sympify(x["pole"])==0
        assert master_terms(e)==set(x["masters"])
        for k,r in x["masters"].items():
            assert C.scalar_label(r)==k
            reps[k]=r
        data[ch]=e
    assert set(data)=={"antighost","vector-antifield"}
    return data,reps,{"masters_sha256":h,"journal_audit_sha256":jh}

def read_vector(path):
    x,h=C.load(path)
    v=S.sympify(x["signed_rational_with_explicit_hat"])
    v+=sum(S.sympify(z)*S.log(int(k)) for k,z in x["bubble_log_coefficients"].items())
    for kind in ("box","triangle"):
        v+=sum(S.sympify(z)*S.Symbol(k) for k,z in x[kind+"_coefficients"].items())
    reps=x["scalar_master_representatives"]
    assert master_terms(v)==set(reps)
    assert all(C.scalar_label(r)==k for k,r in reps.items())
    assert S.sympify(x["signed_scale_log"])==S.sympify(x["signed_pole"])==S.Rational(-28,3)
    assert S.sympify(x["signed_explicit_hat_finite"])==S.Rational(-293,120)
    return v,reps,{"sha256":h,**{k:x[k] for k in ("signed_scale_log","signed_pole","signed_explicit_hat_finite")}}

def numeric_task(x):
    k,r,n=x
    return k,P.scalar(tuple(map(tuple,r)),n)

def main():
    ap=argparse.ArgumentParser()
    for f in ("vector","upper","upper_audit","lower","lower_audit","dest","numeric"):
        ap.add_argument(f,type=Path)
    ap.add_argument("--workers",type=int,default=6)
    a=ap.parse_args()
    upper,ur,uh=read_mixed(a.upper,a.upper_audit)
    lower,lr,lh=read_mixed(a.lower,a.lower_audit)
    vector,vr,vh=read_vector(a.vector)
    reps={**ur,**lr,**vr}
    packets={}
    cancellations={}
    for ch in sorted(upper):
        u,l=upper[ch],lower[ch]
        f=S.expand(u+l)
        packets[ch+"_lower"]=l
        packets[ch+"_complete"]=f
        cancellations[ch]={"upper":dict(info(u)),"lower":dict(info(l)),
                           "shared":len(master_terms(u)&master_terms(l)),
                           "removed":sorted((master_terms(u)|master_terms(l))-master_terms(f))}
    packets["both_mixed_complete"]=S.expand(sum(packets[ch+"_complete"] for ch in upper))
    packets["with_pure_vector"]=S.expand(vector+packets["both_mixed_complete"])
    cancellations["with_pure_vector"]={"removed":sorted((master_terms(vector)|master_terms(packets["both_mixed_complete"]))-master_terms(packets["with_pure_vector"]))}
    output={"scope":"Three linear incoming replacements only; not the full Ward sum.",
            "source_receipts":{"upper":uh,"lower":lh,"vector":vh},"cancellation":cancellations,
            "packets":{k:split(f,reps) for k,f in packets.items()}}
    for k,x in output["packets"].items():
        x["signed_pole"]=vh["signed_pole"] if k=="with_pure_vector" else "0"
        x["signed_explicit_hat_finite"]=vh["signed_explicit_hat_finite"] if k=="with_pure_vector" else "0"
    a.dest.write_text(json.dumps(output,separators=(",",":"))+"\n")
    values={}
    for n in (23,29,35):
        with Pool(a.workers) as pool:
            scalar=dict(pool.map(numeric_task,[(k,r,n) for k,r in sorted(reps.items())]))
        for t,ff in packets.items():
            base=ff.subs({s:0 for s in ff.free_symbols})
            v=[complex(base),*(complex(ff.coeff(S.Symbol(k)))*scalar[k] for k in sorted(master_terms(ff)))]
            c=complex(fsum(x.real for x in v),fsum(x.imag for x in v))
            values.setdefault(t,[]).append({"order":n,"signed_finite_mu2_1":str(c),"literal_finite_mu2_1":str(-c/4)})
        a.numeric.write_text(json.dumps(values,indent=2)+"\n")
    for v in values.values():
        assert abs(complex(v[-1]["signed_finite_mu2_1"])-complex(v[-2]["signed_finite_mu2_1"]))<1e-7

if __name__=="__main__":main()
