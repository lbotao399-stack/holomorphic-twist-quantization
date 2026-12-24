#!/usr/bin/env python3
"""Assemble a g^4 ordinary field Ward probe with an independently computed color."""
import argparse
from importlib.machinery import SourceFileLoader
from pathlib import Path
from hashlib import sha256
import json

import sympy as S

H=Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name,str(H/(name+".py"))).load_module()

R=load("replay-bb-g4-ordinary-rank-four-sewings")
K=load("check-bb-g4-ordinary-rank-four-separated")
Q=R.Q

def marked_targets():
    M=load("check-bb-g4-ordinary-full-ward-probe")
    full=H/"out/bb-g4-independent-hat.json"
    values=[]
    for colors in Q.U.C.PROBES[4]:
        result=M.marked(full,Q.POL,colors)
        values.append({"colors":colors,"literal_bb":str(S.expand(-S.sympify(result["total"])/4)),
                       "ordered_vertex_groups":{k:str(v) for k,v in result["group_coefficients"].items()}})
    dest=H/"out/rank-four-separated/marked-traces.json"
    dest.write_text(json.dumps({"vector_polarizations":Q.POL,"marked_projections":values},indent=2)+"\n")


def comparison(probe):
    marker=json.loads((H/"out/rank-four-separated/marked-traces.json").read_text())
    assert tuple(map(tuple,marker["vector_polarizations"]))==Q.POL
    item=marker["marked_projections"][probe]
    assert tuple(item["colors"])==Q.U.C.PROBES[4][probe]
    assert -sum(S.sympify(x) for x in item["ordered_vertex_groups"].values())/4==S.sympify(item["literal_bb"])
    return S.sympify(item["literal_bb"])


def verify(probe,require=False,only_upper=False):
    colors=Q.U.C.PROBES[4][probe]
    dest=R.OUT if probe==0 else R.OUT/"".join(map(str,colors))
    dest.mkdir(parents=True,exist_ok=True)
    J=load("check-bb-g4-ordinary-lower-finite")
    J.P,J.V,J.C=R.P,R.V,colors
    allowed,_=J.lists()
    lower=[f"lower-{k}-{f}" for k,pack in allowed.items() for f,*q in pack]
    family={"upper":[f"upper-{f}-{probe}" for f in Q.U.NAMES]+
                    [f"{f}-{i}" for f in ("gluino","transverse") for i in (1,2,3)],
            "lower":lower,
            "bulk_four_field":[f"bulk-{i}-{f}" for i in (1,2,3) for f in ("Euler","rigid")],
            "bulk_lower":["bulk-lower"]}
    if only_upper:family={"upper":family["upper"]}
    missing=[]
    sums={}
    records={}
    for key,names in family.items():
        sums[key]=[S.S.Zero]*3
        for name in names:
            f=dest/f"{name}.result.json"
            if not f.exists():
                missing.append(name)
                continue
            obj=json.loads(f.read_text())
            if name=="bulk-lower":
                rows=list(obj.values())
                doubles=None
            else:
                assert tuple(obj["colors"])==colors
                assert tuple(map(tuple,obj["momenta"]))==Q.MOM and tuple(map(tuple,obj["polarizations"]))==Q.POL
                doubles=K.soft_degree(json.loads((dest/f"{name}.direct.json").read_text()))
                rows=[obj]
            packets=[]
            for v in rows:
                p,b=map(S.sympify,(v["pole"],v["barred_finite"]))
                h=S.sympify(v.get("hat_finite",v.get("explicit_hat_finite",v.get("local",{}).get("explicit_hat_finite"))))
                assert b.coeff(Q.F.LOG)==p
                packets.append((p,b,h))
            result=tuple(S.expand(sum(x[k] for x in packets)) for k in range(3))
            records[name]={"pole_barred_finite_hat":list(map(str,result)),
                           "soft_repeated_routes":doubles}
            sums[key]=[S.expand(a+b) for a,b in zip(sums[key],result)]
    out={"colors":colors,"geometry":Q.geometry(),"vector_polarizations":Q.POL,
         "g_order":4,"marked_used_to_compute_ordinary":False,"missing":missing,
         "ordinary_family_sums":{k:list(map(str,v)) for k,v in sums.items()},"records":records}
    if "upper" in family:
        tree_engine=load("check-bb-g4-ordinary-bulk-lower-valence")
        v,_=Q.U.sewn("vector",R.P,R.V)
        tree=tree_engine.tree(tree_engine.sourceFF,("V",)*4,R.P,v,colors,2)
        out["quartic_tree_projection"]=str(tree)
        vector=f"upper-vector-{probe}"
        if vector in records:
            expected=-4*tree
            actual=S.sympify(records[vector]["pole_barred_finite_hat"][0])
            assert actual==expected,(actual,expected)
            out["independent_quartic_pole_check"]={"actual":str(actual),"from_tree":str(expected)}
    if not missing and not only_upper:
        p,b,h=(S.expand(sum(v[j] for v in sums.values())) for j in range(3))
        literal=S.expand(-(b+h)/4)
        assert p==0 and not (b.free_symbols or b.has(S.log)),(p,b,h)
        # Compare only after the exact ordinary reduction and Ward sum.
        marked=comparison(probe)
        assert literal==marked,(literal,marked)
        masters=set().union(*(S.sympify(v[1]).free_symbols for v in sums.values()))
        counts={x:sum(z.name.startswith(x) for z in masters)
                for x in ("box_","triangle_","log_subset_","log_mu2")}
        assert counts["box_"]<=30 and counts["triangle_"]<=25 and counts["log_subset_"]<=15
        out.update({"ordinary_pole_barred_finite_hat":list(map(str,(p,b,h))),
                    "nonlocal_labels_before_final_family_sum":counts,
                    "literal_finite":str(literal),"independent_marked_comparison":str(marked)})
    if require:assert not missing,missing
    fd=dest/("upper-new-color-summary.json" if only_upper else "full-new-color-summary.json")
    fd.write_text(json.dumps(out,indent=2)+"\n")
    if not missing and not only_upper:
        compact=dict(out)
        compact["full_receipt_sha256"]=sha256(fd.read_bytes()).hexdigest()
        compact["records"]={k:{"pole":r["pole_barred_finite_hat"][0],"hat_finite":r["pole_barred_finite_hat"][2],
                                "soft_repeated_routes":r["soft_repeated_routes"],
                                "sha256_of_group_result":sha256((dest/f"{k}.result.json").read_bytes()).hexdigest()}
                            for k,r in records.items()}
        (dest/"compact-trace-receipt.json").write_text(json.dumps(compact,indent=2)+"\n")
    print(colors,"missing",missing,"ordinary",out.get("ordinary_pole_barred_finite_hat"),flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--probe",type=int,choices=range(3))
    p.add_argument("--project-marked",action="store_true")
    p.add_argument("--require-complete",action="store_true")
    p.add_argument("--only-upper",action="store_true")
    a=p.parse_args()
    if a.project_marked:marked_targets()
    else:
        assert a.probe is not None
        verify(a.probe,a.require_complete,a.only_upper)

if __name__=="__main__":main()
