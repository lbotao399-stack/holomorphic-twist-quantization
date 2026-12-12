#!/usr/bin/env python3
"""Combine verified nonlinear and linear incoming source amplitudes."""
import argparse, hashlib, json
from collections import Counter
from importlib.machinery import SourceFileLoader
from pathlib import Path

H=Path(__file__).resolve().parent
V=SourceFileLoader("incoming_levels",str(H/"combine-open-derivative-g4-ordinary-vector-levels.py")).load_module()
S=V.S

def main():
    p=argparse.ArgumentParser()
    p.add_argument("linear",type=Path)
    p.add_argument("nonlinear",type=Path)
    p.add_argument("receipt",type=Path)
    p.add_argument("--replay",type=Path)
    a=p.parse_args()
    if a.replay:assert a.nonlinear.read_bytes()==a.replay.read_bytes(), "Nonlinear replay mismatch"
    linear=json.loads(a.linear.read_text())["verified_linear_incoming_sum"]
    non=json.loads(a.nonlinear.read_text())
    bypacket={r["pair"]+"-"+r["family"]:{
        "colors":r["colors"],"momenta":r["p"],"exterior_coefficient":r["exterior_coefficient"],
        "routed_pole_checks":r["checks"],"wick_counts":r["counts"],
        "amplitude":V.add([tuple(map(S.sympify,r["total"]))])}
        for r in non["rows"]}
    assert len(bypacket)==len(non["rows"])
    cut_checks=Counter(row[-1][0].split("_")[0] for r in non["rows"]
                       for row in r["routes"] if row[-1])
    amt=V.add([tuple(map(S.sympify,non["total"]))])
    total=V.add([V.numbers(linear),V.numbers(amt)])
    print("Independent finite cuts:",dict(cut_checks))
    print("Exact grouped routed residue checks:",sum(r["checks"] for r in non["rows"]))
    print("Nonlinear:",{k:v for k,v in amt.items() if k!="barred_finite"})
    print("Combined incoming:",{k:v for k,v in total.items() if k!="barred_finite"})
    names=lambda d,t:{x.name for x in S.sympify(d["barred_finite"]).free_symbols if x.name.startswith(t+"_")}
    out=dict(route_archive_sha256=hashlib.sha256(a.nonlinear.read_bytes()).hexdigest(),
             cut_checks=dict(sorted(cut_checks.items())),packets=bypacket,
             nonlinear=amt,combined_incoming=total,
             cancelled_linear_boxes=sorted(names(linear,"box")-names(total,"box")),
             cancelled_linear_triangles=sorted(names(linear,"triangle")-names(total,"triangle")))
    transfer_sq=sum(x*x for x in map(sum,zip(*non["rows"][0]["p"])))
    assert transfer_sq==23
    for field,kind in (("cancelled_linear_boxes","box"),("cancelled_linear_triangles","triangle")):
        targets={z for z in names(linear,kind) if str(transfer_sq) in z.split("_")[1:]}
        assert set(out[field])==targets
        assert {z for z in names(amt,kind) if str(transfer_sq) in z.split("_")[1:]}==targets
        assert names(total,kind)==names(linear,kind)-targets
    out["squared_source_transfer"]=transfer_sq
    a.receipt.write_text(json.dumps(out,indent=2)+"\n")
    print("Absent after adding nonlinear:",out["cancelled_linear_boxes"],out["cancelled_linear_triangles"])

if __name__=="__main__":main()
