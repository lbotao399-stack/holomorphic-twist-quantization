#!/usr/bin/env python3
"""Combine independent projected ordinary vector Laurent results in a scalar basis."""
import argparse
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path

import sympy as S

MU = S.Symbol("log_mu2")

def load(p):
    b = p.read_bytes()
    return json.loads(b), sha256(b).hexdigest()

def split(e):
    e = S.expand(e)
    bins = {"box": {}, "triangle": {}}
    for k in e.free_symbols:
        if k == MU:
            continue
        kind = k.name.split("_")[0]
        assert kind in bins, k
        c = e.coeff(k)
        if c:
            bins[kind][k.name] = c
    rational = e.subs({k:0 for k in e.free_symbols})
    logs = {}
    for l in rational.atoms(S.log):
        n, = l.args
        assert n.is_Integer and n>1
        c = rational.coeff(l)
        assert c
        for q, a in S.factorint(n).items():
            logs[q] = logs.get(q, S.S.Zero) + a*c
    rational = rational.subs({l:0 for l in rational.atoms(S.log)})
    assert all(z.is_Rational for c in [rational,*logs.values(),*(v for d in bins.values() for v in d.values())]
               for z in c.as_real_imag())
    return rational, {k:v for k,v in logs.items() if v}, bins

def scalar_label(routes):
    n=len(routes)
    assert n in (3,4)
    d=min(tuple(sum((a-b)**2 for a,b in zip(r,t)) for r,t in combinations(order,2))
          for order in permutations(routes))
    assert min(d)>0
    return ("triangle_" if n==3 else "box_")+"_".join(map(str,d))

def main():
    p=argparse.ArgumentParser()
    for name in ("lower","hexagon","hexagon_contact","dest"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    lo,lo_hash=load(a.lower); hi,hi_hash=load(a.hexagon); contact,chash=load(a.hexagon_contact)
    src=list(lo["topologies"].values())
    assert hi["input_sha256"]==contact["input_sha256"]
    assert S.sympify(contact["signed_pole"])==S.sympify(hi["pole"])
    hat=S.sympify(contact["signed_explicit_hat_finite"])
    pole=S.expand(sum(S.sympify(row["pole"]) for row in src+[hi]))
    evanescent=hat+sum(S.sympify(row["explicit_hat_finite"]) for row in src)
    low=S.expand(sum(S.sympify(row["barred_finite"]) for row in src))
    high=S.sympify(hi["barred_finite"])
    finite=S.expand(low+high)
    assert finite.coeff(MU)==pole==S.Rational(-28,3)
    assert evanescent==S.Rational(-293,120)
    rat,logs,bins=split(finite)
    _,_,lowbins=split(low); _,_,highbins=split(high)
    cancellation={}
    reps={}
    for row in src+[hi]:
        for k,v in row["scalar_masters"].items():
            assert scalar_label(v)==k
            reps[k]=v
    ordered={}
    for kind,d in bins.items():
        x,y=set(lowbins[kind]),set(highbins[kind])
        tot=x|y
        assert set(d)<=tot
        cancellation[kind]={"lower":len(x),"hexagons":len(y),"shared":len(x&y),
                            "cancelled":sorted(tot-set(d)),"surviving":len(d)}
        ordered.update({k:reps[k] for k in sorted(d)})
    def strings(x):return {k:str(v) for k,v in sorted(x.items())}
    result={"lower_sha256":lo_hash,"hexagon_sha256":hi_hash,"hexagon_contact_sha256":chash,
            "normalization":"Multiply the signed completed-curvature result by -1/4 for the literal relative bb source.",
            "signed_pole":str(pole),"signed_scale_log":str(finite.coeff(MU)),
            "signed_explicit_hat_finite":str(evanescent),"signed_rational_barred":str(rat),
            "signed_rational_with_explicit_hat":str(S.expand(rat+evanescent)),
            "bubble_log_coefficients":strings(logs),"box_coefficients":strings(bins["box"]),
            "triangle_coefficients":strings(bins["triangle"]),
            "scalar_master_representatives":ordered,"cancellation":cancellation,
            "lower_geometry":lo["affine_geometry"],"independent_lower_integrations":265,
            "exact_lower_box_cut_comparisons_weighted_by_reflection":sum(row["regular_box_cut_checks"] for row in src)}
    a.dest.write_text(json.dumps(result,indent=1)+"\n")
    print(pole,evanescent,cancellation,flush=True)

if __name__=="__main__":
    main()
