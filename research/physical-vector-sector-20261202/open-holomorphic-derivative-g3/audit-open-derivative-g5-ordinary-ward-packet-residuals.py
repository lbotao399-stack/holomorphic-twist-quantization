#!/usr/bin/env python3
"""Trace residual scalar coefficients to the exact physical Ward packets."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

HERE=Path(__file__).resolve().parent
F=SourceFileLoader("packets",str(HERE/"combine-open-derivative-g5-gluino-pair-and-previous-linear.py")).load_module()

def main():
    p=ArgumentParser()
    for k in ("dir","ward","targets","output"):p.add_argument(k,type=Path)
    p.add_argument("--full-gauge",action="store_true")
    p.add_argument("--fixed-exterior-colors",action="store_true",
                   help="Require both corrected full outgoing packets and trace the corrected residual basis")
    a=p.parse_args()
    ward=json.loads(a.ward.read_text())
    roots=ward["source_sha256"]
    terms={}
    def add(name,filename,sign=1,path=(),field=True,hash_key=None):
        raw=(a.dir/filename).read_bytes()
        if hash_key is not None:assert sha256(raw).hexdigest()==roots[hash_key],filename
        expr=json.loads(raw)
        for x in path:expr=expr[x]
        if field:expr=expr["signed_exact_mu2_1_including_hat"]
        assert name not in terms
        terms[name]=S.expand(-S.Rational(sign,4)*F.decode(expr)[0])
    add("incoming_base","g5-verified-partial-ward-plus-p0-five-and-04.json",hash_key="incoming")
    add("incoming_pair02","g5-nonlinear-word-02-rigid-summary.json",path=("total",),hash_key="pair02")
    for idx in ("01-rigid","12","13","23","24","34"):
        filename=f"g5-nonlinear-word-{idx}-summary.json"
        q=json.loads((a.dir/filename).read_text())
        for i,packet in enumerate(q["packets"]):
            add("incoming_pair_"+idx+"_"+str(i),filename,path=("packets",i),hash_key=filename)
    for name,ch in [("rigid-plus-six","rigid-plus"),("rigid-minus-six","rigid-minus"),("power-one-five","finite_channel_total")]:
        filename=f"g5-antifield-{name}-analytic.json"
        add("incoming_antifield_"+name,filename,path=("results",ch),field=False,hash_key=filename)
    add("bulk_lower","g5-bulk-lower-summary.json",hash_key="bulk")
    add("bulk_middle","g5-bulk-middle-summary.json",hash_key="bulk_middle")
    for slot,name in [(1,"upper-partial-repeated"),(3,"upper-spectator-three-check"),(4,"upper-spectator-four-check")]:
        filename=f"g5-bulk-{name}.json"
        for i,packet in enumerate(json.loads((a.dir/filename).read_text())["packets"]):
            add(f"bulk_slot_{slot}_"+packet["channel"],filename,path=("packets",i),hash_key=filename)
    if a.fixed_exterior_colors:
        add("rigid_outgoing","g5-color-fixed-rigid-summary.json",sign=-1,hash_key="rigid_outgoing")
        add("gauge_outgoing","g5-color-fixed-gauge-summary.json",sign=-1,hash_key="gauge_outgoing")
        gauge="full_fixed_exterior_colors"
    else:
        add("rigid_outgoing","g5-outgoing-rigid-full-summary.json",sign=-1,hash_key="rigid_outgoing")
        gauge="full" if a.full_gauge else "low"
        add("gauge_outgoing",f"g5-outgoing-gauge-{gauge}-summary.json",sign=-1,hash_key="gauge_outgoing")
    expected=-F.decode(ward["signed_exact_mu2_1_including_hat"])[0]/4
    total=S.expand(sum(terms.values()))
    assert S.expand(total-expected)==0
    target=json.loads(a.targets.read_text())
    trace={}
    if a.fixed_exterior_colors:
        labels={x.name for x in total.free_symbols}
        primes={x.args[0] for x in total.atoms(S.log)}
        assert all(x.is_Integer and S.isprime(int(x)) for x in primes)
        labels.update("log_"+str(x) for x in primes)
        labels.update(target["literal_rigid_outgoing_box_coefficients"])
        assert all(label.startswith(("box_","triangle_","log_")) for label in labels)
    else:
        labels=target["targets"].keys()|target["unsupported_by_nonzero_high_gauge_polynomials"].keys()
    for label in sorted(labels):
        key=S.log(int(label[4:])) if label.startswith("log_") else S.Symbol(label)
        t={k:str(v.coeff(key)) for k,v in terms.items() if v.coeff(key)}
        assert S.expand(sum(map(S.sympify,t.values()))-total.coeff(key))==0
        if a.fixed_exterior_colors:
            independent=target["literal_rigid_outgoing_box_coefficients"].get(label)
            if independent is not None:
                assert terms["rigid_outgoing"].coeff(key)==-S.sympify(independent),(label,t,independent)
        else:
            data=target["targets"].get(label)
            if data is None:
                independent=S.sympify(target["unsupported_by_nonzero_high_gauge_polynomials"][label])
            else:
                independent=S.sympify(data["literal_ordinary_after_high" if a.full_gauge else "literal_ordinary_before_high"])
            assert total.coeff(key)==independent,(label,total.coeff(key),independent)
        trace[label]={"literal_sum":str(total.coeff(key)),"packet_coefficients":t}
    counts=dict(Counter(tag.split("_")[0] for s in total.free_symbols if (tag:=s.name)))
    if a.fixed_exterior_colors:
        counts["bubble_log"]=len(primes)
    a.output.write_text(json.dumps({"gauge":gauge,"verified_family_count":len(terms),"residual_symbol_counts":counts,
                                   "trace":trace},indent=1)+"\n")
    print("Exact sum agrees for",len(terms),"packets and",len(trace),"independent target labels",counts,flush=True)

if __name__=="__main__":
    main()
