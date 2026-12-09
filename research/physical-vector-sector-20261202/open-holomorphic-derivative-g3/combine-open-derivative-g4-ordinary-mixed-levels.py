#!/usr/bin/env python3
"""Combine linear incoming source graphs; leave nonlinear Ward sewings separate."""
import argparse, hashlib, json
from importlib.machinery import SourceFileLoader
from pathlib import Path

H=Path(__file__).resolve().parent
V=SourceFileLoader("mixed_levels",str(H/"combine-open-derivative-g4-ordinary-vector-levels.py")).load_module()
S=V.S

def main():
    a=argparse.ArgumentParser()
    a.add_argument("prior",type=Path)
    a.add_argument("mixed_lower",type=Path)
    a.add_argument("dest",type=Path)
    p=a.parse_args()
    prev,raw=(json.loads(f.read_text()) for f in (p.prior,p.mixed_lower))
    rows={f"{ch}-{i}":V.add([tuple(map(S.sympify,(pole,f,hat)))]) for ch,i,pole,f,hat in raw["sums"]}
    for key in ("antighost-1","antighost-3","vector-antifield-1","vector-antifield-2","vector-antifield-3"):
        assert key in rows
    assert "antighost-2" not in rows
    mixed=V.add(map(V.numbers,rows.values()))
    lin=V.add(map(V.numbers,(prev["combined_incoming_partial"],mixed)))
    stats={k:raw[k] for k in ("raw_sha256","word_route_local_checks","max_rank",
                               "orientation_reversals","differentiated_cut_checks")}
    stats["reduction_sha256"]=hashlib.sha256(p.mixed_lower.read_bytes()).hexdigest()
    stats["word_slot_channel_pairs"]=len(raw["counts"])
    stats["nonzero_word_slot_channel_pairs"]=sum(v[3]>0 for v in raw["counts"])
    out={"validation":stats,"lower_by_replaced_slot":rows,"mixed_lower_total":mixed,
         "verified_linear_incoming_sum":lin}
    p.dest.write_text(json.dumps(out,indent=2)+"\n")
    for k,v in (*rows.items(),("mixed_lower_total",mixed),("verified_linear_incoming_sum",lin)):
        print(k,{k:x for k,x in v.items() if k!="barred_finite"},flush=True)
    print(stats,flush=True)

if __name__=="__main__":main()
