#!/usr/bin/env python3
"""Assemble the ordinary UV, nonlocal and rational parts independently."""
from pathlib import Path
import argparse,json
import sympy as S

H=Path(__file__).resolve().parent/"out"
def main():
    cmd=argparse.ArgumentParser()
    cmd.add_argument("--spin",type=int,choices=(2,3),default=2)
    cmd.add_argument("--sample",type=int,choices=(0,1),default=0)
    args=cmd.parse_args()
    suffix=f"{args.spin}"+(f"-sample{args.sample}" if args.sample else "")
    parts={}
    for section in ("upper","lower","bulk"):
        data=json.loads((H/f"bb-g3-ordinary-plus-antifield-{section}-{suffix}.json").read_text())
        for name,x in data["groups"].items():
            parts[section+"_"+name]=list(map(S.sympify,x["sum"]))
    marked=json.loads((H/"bb-g3-marked-plus-antifield-tensor.json").read_text())
    assert marked["total_marked_tensor"]==["0"]*16
    logs=sorted(set().union(*(x[1].atoms(S.log) for x in parts.values())),key=str)
    lt={x:S.Symbol(f"independent_log_{j}") for j,x in enumerate(logs)}
    basis=sorted(set().union(*(v[1].free_symbols for v in parts.values())),key=str)
    ans=[S.expand(sum(x[j] for x in parts.values())) for j in range(3)]
    tags=S.expand(sum(x[1].xreplace(lt) for x in parts.values()))
    omit_aux=S.expand(ans[1]-parts["upper_vary_auxiliary_antifield_to_plus"][1])
    omit_bulk=S.expand(ans[1]-sum(x[1] for k,x in parts.items() if k.startswith("bulk_")))
    print("pole, barred finite, hat finite",ans,flush=True)
    print("separated nonlocal and finite:",tags,flush=True)
    receipt={"spin":args.spin,"sample":args.sample,"total":list(map(str,ans)),
             "total_with_independent_log_tags":str(tags),
             "master_tags_before_sum":list(map(str,basis+logs)),
             "omit_auxiliary_antifield_finite":str(omit_aux),
             "omit_vector_spectator_bulk_finite":str(omit_bulk)}
    (H/f"bb-g3-plus-antifield-comparison-{suffix}.json").write_text(json.dumps(receipt,indent=1)+"\n")
    assert ans==[0,0,0] and tags==0,receipt
    assert any(str(a).startswith("box_") for a in omit_aux.free_symbols)
    assert omit_bulk.has(S.log),omit_bulk
if __name__=="__main__":main()
