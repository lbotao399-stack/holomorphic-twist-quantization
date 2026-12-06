#!/usr/bin/env python3
"""Compare ordinary and marked g^3 Ward projections on the same literal bb operator."""
from pathlib import Path
import argparse,json
import sympy as S

H=Path(__file__).resolve().parent/"out"
def run(spin,sample=0):
    suffix=f"-sample{sample}" if sample else ""
    all_parts=[]
    bulk_groups={}
    def ordinary(k):
        r=json.loads((H/f"bb-g3-ordinary-minus-antifield-{k}-{spin}{suffix}.json").read_text())
        for label,group in r["groups"].items():
            row=group["sum"] if isinstance(group,dict) else group
            all_parts.append(S.sympify(row[1]))
            if k=="bulk":bulk_groups[label]=tuple(map(S.sympify,row))
        return list(map(S.sympify,r["total"]))
    upper,lower,bulk=map(ordinary,("upper","lower","bulk"))
    raw=list(map(S.expand,map(sum,zip(upper,lower,bulk))))
    marked=json.loads((H/f"bb-g3-marked-minus-antifield-{spin}{suffix}.json").read_text())
    assert all(S.sympify(x[0])==0 for part in marked.values() for x in part.values())
    mark=S.expand(sum(S.sympify(x[1]) for part in marked.values() for x in part.values()))
    logs=sorted(set().union(*(x.atoms(S.log) for x in all_parts)),key=str)
    sub={x:S.Symbol(f"independent_log_{j}") for j,x in enumerate(logs)}
    basis=set().union(*(x.free_symbols for x in all_parts),set(sub.values()))
    separated=S.expand(sum(x.xreplace(sub) for x in all_parts))
    assert not (separated.free_symbols & basis),(separated,basis)
    assert S.expand(separated-raw[1])==0
    omission=tuple(S.expand(a-sum(x[j] for key,x in bulk_groups.items() if key.startswith("vector_spectator_")))
                   for j,a in enumerate(raw))
    assert any(str(v).startswith("triangle_") for v in omission[1].free_symbols)
    print("ordinary pole",raw[0],flush=True)
    print("ordinary finite masters",sorted(map(str,raw[1].free_symbols)),flush=True)
    print("ordinary barred",raw[1],flush=True)
    print("ordinary explicit hats",raw[2],flush=True)
    print("independent marked",mark,flush=True)
    d=S.expand(sum(raw[1:])-mark)
    r={"spin":spin,"ordinary":[str(x) for x in raw],"marked":str(mark),
       "signed_difference":str(d),"literal_bb_physical_antifield":str(mark/4),
       "cancelled_independent_master_tags":sorted(map(str,basis-set(sub.values())))+list(map(str,logs)),
       "remove_vector_tree_spectator_bulk_control":list(map(str,omission))}
    (H/f"bb-g3-minus-antifield-comparison-{spin}{suffix}.json").write_text(json.dumps(r,indent=1)+"\n")
    assert raw[0]==0 and d==0,r

if __name__=="__main__":
    cmd=argparse.ArgumentParser()
    cmd.add_argument("--spin",type=int,choices=(2,3),default=2)
    cmd.add_argument("--sample",type=int,choices=(0,1),default=0)
    args=cmd.parse_args()
    run(args.spin,args.sample)
