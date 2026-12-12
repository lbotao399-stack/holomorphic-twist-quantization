#!/usr/bin/env python3
"""Merge the two-gluino channel with the three previously checked linear families."""
import argparse,json
from pathlib import Path
from importlib.machinery import SourceFileLoader
import sympy as S
H=Path(__file__).resolve().parent
C=SourceFileLoader("vector",str(H/"combine-open-derivative-g5-ordinary-vector.py")).load_module()

def decode(d):
    r=S.sympify(d["signed_rational_with_explicit_hat"])
    r+=sum(S.sympify(v)*S.log(int(k)) for k,v in d["bubble_log_coefficients"].items())
    for group in ('box','triangle'):
        r+=sum(S.sympify(v)*S.Symbol(k) for k,v in d[group+"_coefficients"].items())
    reps=d["scalar_master_representatives"]
    assert set(reps)=={s.name for s in r.free_symbols}
    assert all(C.scalar_label(q)==k for k,q in reps.items())
    return r,reps

def export(e,reps):
    rat,logs,bins=C.split(e)
    return {"signed_rational_with_explicit_hat":str(rat),"bubble_log_coefficients":{str(k):str(v) for k,v in sorted(logs.items())},
            **{kind+"_coefficients":{k:str(v) for k,v in sorted(g.items())} for kind,g in bins.items()},
            "scalar_master_representatives":{s.name:reps[s.name] for s in sorted(e.free_symbols,key=lambda x:x.name)}}

def main():
    p=argparse.ArgumentParser()
    for f in ("previous","upper","lower","upper_numeric","lower_numeric","previous_numeric","dest","numeric"):p.add_argument(f,type=Path)
    a=p.parse_args()
    old,ho=C.load(a.previous);up,hu=C.load(a.upper);low,hl=C.load(a.lower)
    x,xc=decode(old);y,yc=decode(up);z,zc=decode(low)
    assert S.sympify(old["signed_pole"])==S.Rational(-28,3)
    assert S.sympify(old["signed_explicit_hat_finite"])==S.Rational(-293,120)
    assert all(S.sympify(obj[k])==0 for obj in (up,low) for k in ("signed_pole","signed_explicit_hat_finite"))
    gluino=S.expand(y+z)
    combined=S.expand(x+gluino)
    reps={**yc,**zc,**xc}
    def names(e):return {s.name for s in e.free_symbols}
    result={"scope":"Ordinary pure-vector, vector-antifield, shifted-antighost and intrinsic two-gluino linear families only",
            "source_sha256":{"previous_three":ho,"gluino_upper":hu,"gluino_lower":hl},
            "full_gluino_pair":{"signed_pole":"0","signed_explicit_hat_finite":"0",**export(gluino,reps)},
            "sum_of_four":{"signed_pole":old["signed_pole"],"signed_explicit_hat_finite":old["signed_explicit_hat_finite"],**export(combined,reps)},
            "exact_master_cancellations":{"gluino_upper_and_lower":sorted((names(y)|names(z))-names(gluino)),
                                        "adding_gluino_to_preceding":sorted((names(x)|names(gluino))-names(combined))}}
    a.dest.write_text(json.dumps(result,separators=(',',':'))+'\n')
    un,ul=C.load(a.upper_numeric)
    ln,ll=C.load(a.lower_numeric)
    on,ol=C.load(a.previous_numeric)
    u,l,x=complex(un[-1]["literal_finite"]),complex(ln[-1]["literal_finite"]),complex(on["with_pure_vector"][-1]["literal_finite_mu2_1"])
    q={"source_sha256":{"previous_three":ol,"gluino_upper":ul,"gluino_lower":ll},
       "literal_g5_over_4pi_squared":{"upper_gluino":str(u),"lower_gluino":str(l),"full_gluino":str(u+l),
                                     "previous_linear_families":str(x),"sum_of_four":str(u+l+x)}}
    a.numeric.write_text(json.dumps(q,indent=1)+'\n')
    print(q,flush=True)
if __name__=="__main__":main()
