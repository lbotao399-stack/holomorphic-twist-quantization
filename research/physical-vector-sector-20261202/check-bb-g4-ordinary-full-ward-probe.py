#!/usr/bin/env python3
"""Combine independent ordinary g4 graphs and compare a separately marked local replay."""
from collections import defaultdict,Counter
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import product
from math import prod
from pathlib import Path
import hashlib,json
import sympy as S
d=Path(__file__).resolve().parent
U=SourceFileLoader("probe",str(d/"check-bb-g4-ordinary-remaining-upper.py")).load_module()
T,C,L=U.T,U.C,U.L
out=d/"out"

def read(name):
    return json.loads((out/name).read_text())

def ordinary():
    upper=read("bb-g4-ordinary-upper-finite-combined.json")
    lower=read("bb-g4-ordinary-lower-finite-combined.json")
    lb=read("bb-g4-bulk-lower-valence-finite.json")
    bulk=[read(f"bb-g4-bulk-four-field-{j}-{k}.json") for j in (1,2,3) for k in ("Euler","rigid")]
    assert all(S.sympify(x["pole"])==0 for x in bulk)
    p0=sum(S.sympify(x["pole"]) for x in (upper,lower,lb,*bulk))
    b=S.expand(sum(S.sympify(x["barred_finite"]) for x in (upper,lower,lb,*bulk)))
    h=sum(S.sympify(x["explicit_hat_finite"]) for x in (upper,lower,lb))
    residual=S.expand(S.expand_log(b,force=True))
    assert p0==0,(upper["pole"],lower["pole"],lb["pole"])
    assert not residual.free_symbols and not residual.has(S.log),residual
    print("Ordinary pole",p0,"barred finite",residual,"explicit hats",h,"total",S.expand(residual+h),flush=True)
    return p0,residual,h,S.expand(residual+h)

@lru_cache(None)
def group(key,colors):
    fs,ds=json.loads(key)
    ext=dict(zip("CDEG",colors))
    labels=sorted(set(x for t in fs+ds for x in t)|{"A","B"})
    independent=[k for k in labels if k not in ext and k!="B"]
    result=0
    for a in product((1,2,3),repeat=len(independent)):
        c=ext|dict(zip(independent,a))
        c["B"]=c["A"]
        if all(c[x]==c[y] for x,y in ds):
            result+=prod(C.structure(*(c[i] for i in t)) for t in fs)
    return result

def marked(filename,polarizations=None,colors=None):
    p=Path(filename)
    raw=p.read_bytes()
    pin=hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()
    a=json.loads(raw)
    canonical=hashlib.sha256(json.dumps(a,sort_keys=True,separators=(",",":")).encode()).hexdigest()
    assert canonical=="6cf9c2869e7834ad866b7ffe524bcea2e516d10606b9a37652dd46658e237c0c",canonical
    assert set(a)=={"g4_LVVV","g4_LVVV_D0"} and not a["g4_LVVV_D0"]
    v=T.POL if polarizations is None else polarizations
    colors=C.PROBES[4][0] if colors is None else tuple(colors)
    sub={S.Symbol(x): int(z) for x,z in zip(("Lp0","Lm0","Lb0_0","Lb0_1"),v[0])}
    for j in (1,2,3):
        sub.update({S.Symbol(name):L.num(c) for name,c in
                    zip([f"Vp{j}_0",f"Vp{j}_1",f"Vm{j}_0",f"Vm{j}_1"],L.A4@v[j])})
    sig=defaultdict(lambda:S.Integer(0))
    per=Counter()
    for label,col in a["g4_LVVV"].items():
        for key,row in col.items():
            assert S.sympify(row["pole"])==0
            w=group(key,colors)
            if not w:continue
            kg=label.split(" :: ")[0]
            vv=S.sympify(row["fin"]).xreplace(sub)
            assert not vv.free_symbols
            vv=S.expand(w*vv)
            if vv:
                sig[kg]+=vv
                per[kg]+=1
    tot=S.expand(sum(sig.values()))
    print("Separately marked residue",tot,"groups",dict(sig),flush=True)
    return {"local_json_git_blob":pin,"prior_reference_git_blob":"ef0d1b49eb436adc8143c488539bbcf66d309397","canonical_sha256":canonical,"total":str(tot),"group_coefficients":{k:str(v) for k,v in sorted(sig.items())},
            "nonzero_projected_records":dict(sorted(per.items())),"bulk_marked_records":0}

def main():
    p0,b,h,s=ordinary()
    m=marked(out/"bb-g4-independent-hat.json")
    exp=S.sympify(m["total"])
    assert s==exp,(s,exp)
    answer={"ordinary_pole":str(p0),"ordinary_barred_finite":str(b),"ordinary_explicit_hat":str(h),
            "ordinary_total":str(s),"marked":m,"ordinary_minus_marked":str(S.expand(s-exp)),
            "literal_bb":str(S.expand(-s/4))}
    (out/"bb-g4-ordinary-full-ward-probe.json").write_text(json.dumps(answer,indent=1)+"\n")
    print("Exact agreement, literal bb",answer["literal_bb"],flush=True)

if __name__=="__main__":main()
