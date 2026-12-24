#!/usr/bin/env python3
"""Upper bound on true-transfer master support from remaining exterior sewings."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from itertools import product
from pathlib import Path
import json

H=Path(__file__).resolve().parent
T=SourceFileLoader("transfer_labels",str(H/"check-open-derivative-g5-transfer-master-labels.py")).load_module()
ORIGINAL=T.PRIMARY

def add(vs):
    rows=tuple(vs)
    return tuple(sum(x[j] for x in rows) for j in range(4))

def possible(rows,n):
    """At full transfer the selected route intervals partition all legs."""
    d=n-1
    out=set()
    for assign in product(range(d),repeat=len(rows)):
        if len(set(assign))<d:continue
        groups=[add(v for i,v in zip(assign,rows) if i==j) for j in range(d)]
        nodes=[(0,0,0,0)]
        for g in groups:nodes.append(add((nodes[-1],g)))
        assert nodes[-1]==add(rows)
        assert len(set(nodes))==n
        out.add(T.label(nodes))
    return out

def main():
    p=ArgumentParser()
    for k in ("census","partial_exact","dest"):p.add_argument(k,type=Path)
    p.add_argument("--remove-01",action="store_true",help="Exclude the 01 rigid action packet once actually added")
    q=p.parse_args()
    pending=[]
    d=json.loads(q.census.read_text())
    for s in d["sewings"]:
        pair=s["exterior_slots"]; fam=s["family"]
        if len(pair)!=2 or fam.startswith("gauge"):continue
        if pair in {"02","04"} and fam in {"bulk-minus","bulk-plus","source-minus"}:continue
        if q.remove_01 and (pair,fam)==("01","bulk-plus"):continue
        assert len(s["momenta"])==4
        i,j=map(int,pair)
        x=tuple(map(tuple,s["momenta"]))
        assert sorted(x)==sorted([add((ORIGINAL[i],ORIGINAL[j])),*(v for k,v in enumerate(ORIGINAL) if k not in (i,j))])
        pending.append((pair,fam,x))
    assert len(pending)==(10 if q.remove_01 else 11)
    p0=json.loads(q.partial_exact.read_text())
    keys={p:[x for x in p0["signed_exact_mu2_1_including_hat"][p+"_coefficients"]]
          for p in ("box","triangle")}
    true=T.census(ORIGINAL)["scalar_labels"]
    out={"remaining_packets":[[pair,fam] for pair,fam,x in pending],"scope":"Kinematic upper bound before color, Lorentz numerator, or cancellation."}
    for n,f in ((4,"box"),(3,"triangle")):
        current=set(keys[f])&set(true[n]["true_only"])
        covered=set()
        batches={}
        for pair,fam,x in pending:
            r=possible(x,n)
            # For these original Euclidean momenta the norm-30 true
            # labels are distinct from all proper-subset norm aliases.
            assert r<=set(true[n]["true_only"])
            valid=r&current
            batches[pair+"/"+fam]=len(valid)
            covered|=valid
        out[f]={"current_true_full_transfer":len(current),"reachable_in_remaining_quadratic_sewings":len(covered),
                "unreachable_in_remaining_quadratic_sewings":sorted(current-covered),
                "unreachable_signed_curvature_coefficients":{
                  k:p0["signed_exact_mu2_1_including_hat"][f+"_coefficients"][k] for k in sorted(current-covered)},
                "per_packet_upper_bound":batches}
    q.dest.write_text(json.dumps(out,indent=1)+"\n")
    print({f:{k:len(x) if isinstance(x,list) else x for k,x in out[f].items() if not isinstance(x,dict)}
           for f in ("box","triangle")},flush=True)

if __name__=="__main__":main()
