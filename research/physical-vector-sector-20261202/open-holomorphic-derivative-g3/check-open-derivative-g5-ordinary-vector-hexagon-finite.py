#!/usr/bin/env python3
"""Audit the complete barred finite reduction against the independent four-cuts."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import sympy as S

def main():
    arg=argparse.ArgumentParser()
    arg.add_argument("local",type=Path)
    arg.add_argument("masters",type=Path)
    arg.add_argument("boxes",type=Path)
    arg.add_argument("dest",type=Path)
    a=arg.parse_args()
    local=json.loads(a.local.read_text())
    master=json.loads(a.masters.read_text())
    cut=json.loads(a.boxes.read_text())
    assert cut["raw_sha256"]==master["input_sha256"]==local["raw_sha256"]
    assert master["routes"]==local["pinched_pentagons"]
    f=S.expand(S.sympify(master["barred_finite"]))
    pole=S.sympify(master["pole"])
    assert pole==S.sympify(local["barred_pole"])
    mu=S.Symbol("log_mu2")
    assert f.coeff(mu)==pole
    readout={}
    leftovers=f-pole*mu
    for kind in ("box","triangle"):
        co={str(z):f.coeff(z) for z in f.free_symbols if z.name.startswith(kind+"_")}
        assert all(co.values())
        leftovers-=sum(S.Symbol(z)*c for z,c in co.items())
        readout[kind]={z:str(c) for z,c in sorted(co.items())}
    assert readout["box"]==cut["box_coefficients"]
    assert set(master["scalar_masters"])==set(readout["box"])|set(readout["triangle"])
    leftovers=S.expand(leftovers)
    assert not leftovers.free_symbols
    bubble_logs={}
    primes=defaultdict(lambda:S.S.Zero)
    for z in sorted(leftovers.atoms(S.log),key=str):
        x,=z.args
        assert x.is_Integer and x>0
        c=leftovers.coeff(z)
        bubble_logs[str(x)]=str(c)
        for prime,e in S.factorint(int(x)).items():
            primes[prime]+=c*e
    rational=leftovers.subs({z:0 for z in leftovers.atoms(S.log)})
    assert S.re(rational).is_Rational and S.im(rational).is_Rational
    hat=S.sympify(local["explicit_hat_finite"])
    rec={"input_sha256":master["input_sha256"],"pentagon_routes":master["routes"],
         "signed_pole":str(pole),"signed_scale_log_coefficient":str(f.coeff(mu)),
         "signed_barred_rational":str(rational),"signed_explicit_hat_finite":str(hat),
         "signed_rational_with_explicit_hat":str(S.expand(rational+hat)),
         "bubble_log_coefficients":bubble_logs,
         "prime_log_coefficients":{str(k):str(S.expand(v)) for k,v in sorted(primes.items()) if v},
         "box_count":len(readout["box"]),"triangle_count":len(readout["triangle"]),
         "unreduced_scalar_pentagons":0}
    for kind,co in readout.items():
        rec[kind+"_coefficients"]=co
    rec["scalar_master_representatives"]=master["scalar_masters"]
    a.dest.write_text(json.dumps(rec,separators=(",",":"))+"\n")
    print({k:v for k,v in rec.items() if k not in (
        "box_coefficients","triangle_coefficients","scalar_master_representatives",
        "prime_log_coefficients","bubble_log_coefficients")},flush=True)
if __name__=="__main__":main()
