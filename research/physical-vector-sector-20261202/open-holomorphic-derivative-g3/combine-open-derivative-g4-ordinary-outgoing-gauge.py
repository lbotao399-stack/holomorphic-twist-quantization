#!/usr/bin/env python3
"""Compare exchanged external vectors and subtract the verified gauge amplitude."""
import argparse, hashlib, json
from collections import Counter
from importlib.machinery import SourceFileLoader
from pathlib import Path
H=Path(__file__).resolve().parent
V=SourceFileLoader("difference_levels",str(H/"combine-open-derivative-g4-ordinary-vector-levels.py")).load_module()
S=V.S

def main():
    p=argparse.ArgumentParser()
    p.add_argument("prior",type=Path)
    p.add_argument("gauge",type=Path)
    p.add_argument("exchanged",type=Path)
    p.add_argument("dest",type=Path)
    a=p.parse_args()
    i,r,x=(json.loads(p.read_text()) for p in (a.prior,a.gauge,a.exchanged))
    stats=V.numbers(r)
    assert r["g"]==x["g"]==4 and not r["exchanged"] and x["exchanged"]
    assert stats==V.numbers(x)
    cuts={}
    finite={}
    for label,q in (("original",r),("exchanged",x)):
        cuts[label]=dict(sorted(Counter(len(row[0]) for row in q["routes"] if row[-1] is not None).items()))
        finite[label]=len(q["routes"])
    incoming=i["incoming_minus_outgoing_rigid"]
    sub=V.add([V.numbers(incoming),tuple(-x for x in stats)])
    out=dict(outgoing_gauge=V.add([stats]),incoming_minus_both_outgoing=sub,
             ward_scope="Separate bulk and counterterms are not included.",
             exchange_checked=True,full_tensor_checks=sum(x[5] for x in r["words"]),
             local_word_route_checks=sum(x[-1] for x in r["words"]),
             cut_checks=cuts,route_count=finite,raw_wick_sha256=r["wick_sha256"],
             reduced_sha256=hashlib.sha256(a.gauge.read_bytes()).hexdigest())
    names=lambda d,t:{x.name for x in S.sympify(d["barred_finite"]).free_symbols if x.name.startswith(t+"_")}
    out["removed_master_labels"]={}
    out["new_master_labels"]={}
    for t in ("box","triangle"):
        out["removed_master_labels"][t]=sorted(names(incoming,t)-names(sub,t))
        out["new_master_labels"][t]=sorted(names(sub,t)-names(incoming,t))
    a.dest.write_text(json.dumps(out,indent=2)+"\n")
    for k in ("outgoing_gauge","incoming_minus_both_outgoing"):
        print(k,{j:z for j,z in out[k].items() if j!="barred_finite"})
    for k in ("full_tensor_checks","local_word_route_checks","cut_checks","route_count"):print(k,out[k])

if __name__=="__main__":main()
