#!/usr/bin/env python3
"""Audit the complete ordinary rank-four Ward sum, or list missing inputs."""
import argparse
from collections import Counter
from importlib.machinery import SourceFileLoader
import json
from itertools import combinations
from math import prod
from pathlib import Path
import sympy as S

HERE=Path(__file__).resolve().parent
def load(key,name):
    return SourceFileLoader(key,str(HERE/name)).load_module()
R=load("rank_four_sewing_audit","replay-bb-g4-ordinary-rank-four-sewings.py")
Q=R.Q
OUT=R.OUT

def soft_degree(rows):
    n=0
    for rt,poly in rows:
        double=[r for r,m in Counter(map(tuple,rt)).items() if m==2]
        if not double:continue
        assert len(double)==1
        p=tuple(-v for v in double[0])
        value=sum(S.sympify(c)*prod(v**s for v,s in zip(p,k)) for k,c in poly)
        assert S.expand(value)==0,(rt,value)
        n+=1
    return n

def verify():
    sums={}
    missing=[]
    families={"upper":[f"upper-{x}-0" for x in Q.U.NAMES]+
                       [f"{x}-{i}" for x in ("gluino","transverse") for i in (1,2,3)],
              "lower":[f"lower-{x}-{y}" for x in ("02","03") for y in ("source-minus","bulk-plus","bulk-minus")]+
                       [f"lower-{x}-{y}" for x in ("12","13") for y in ("gluino-pair","vector-antifield")]+
                       ["lower-123-vector-antifield"],
              "four_field_bulk":[f"bulk-{i}-{k}" for i in (1,2,3) for k in ("Euler","rigid")],
              "lower_valence_bulk":["bulk-lower"]}
    for family,items in families.items():
        parts=[]
        repeat=0
        for x in items:
            path=OUT/f"{x}.result.json"
            if not path.exists():
                missing.append(x)
                continue
            d=json.loads(path.read_text())
            if x=="bulk-lower":
                parts.extend(d.values())
                continue
            rows=json.loads((OUT/f"{x}.direct.json").read_text())
            repeat+=soft_degree(rows)
            parts.append(d)
        p,b=map(S.expand,(sum(S.sympify(x[k]) for x in parts) for k in ("pole","barred_finite")))
        h=S.expand(sum(S.sympify(x.get("hat_finite",x.get("explicit_hat_finite",x.get("local",{}).get("explicit_hat_finite")))) for x in parts))
        assert b.coeff(Q.F.LOG)==p
        sums[family]={"pole":str(p),"barred_finite":str(b),"hat_finite":str(h),
                      "soft_convergent_repeated_routes":repeat,"records":len(parts)}
    return sums,missing

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--require-complete",action="store_true")
    a=parser.parse_args()
    M=load("rank_four_marked_audit","check-bb-g4-ordinary-full-ward-probe.py")
    pol=Q.POL
    euler=R.np.einsum("m,mab->ab",R.P[0],R.np.array([R.U.M.C4@g for g in R.U.M.GAM]))@(1j*R.V[0])
    assert [R.U.L.num(z) for z in euler[:2]]==[S.I,-2*S.I]
    targets=[S.expand(-S.sympify(M.marked(HERE/"out/bb-g4-independent-hat.json",pol,colors)["total"])/4)
             for colors in ((1,1,2,2),(1,2,1,2),(1,2,2,1))]
    assert targets==[S.Rational(3,2),-S.Rational(3,4),-S.Rational(3,4)]
    A=load("rank_four_tree_pole","check-bb-g4-ordinary-bulk-lower-valence.py")
    pv,_=R.U.sewn("vector",R.P,R.V)
    tree=A.tree(A.sourceFF,("V",)*4,R.P,pv,R.COL,2)
    assert tree==-4
    vector_result=OUT/"upper-vector-0.result.json"
    if vector_result.exists():
        assert S.sympify(json.loads(vector_result.read_text())["pole"])==-4*tree
    sums,missing=verify()
    receipt={"geometry":Q.geometry(),"colors":R.COL,"independent_marked_targets":list(map(str,targets)),
             "gluino_euler_components":list(map(str,map(R.U.L.num,euler[:2]))),
             "quartic_tree_projection":str(tree),"expected_pure_vector_pole":str(-4*tree),
             "ordinary_complete":not missing,"ordinary_families":sums,"missing":missing}
    if not any(not k.startswith(("upper-","gluino-","transverse-")) for k in missing):
        lower_bulk=[v for k,v in sums.items() if k!="upper"]
        p=S.expand(sum(S.sympify(x["pole"]) for x in lower_bulk))
        b=S.expand(sum(S.sympify(x["barred_finite"]) for x in lower_bulk))
        assert -p==-4*tree
        receipt["nonlocal_upper_targets_inferred_from_ordinary_other_families"]={
            "pole":str(-p),
            "coefficients":{str(z): str(-b.coeff(z)) for z in sorted(b.free_symbols,key=str)}}
    if not missing:
        p,b,h=map(S.expand,(sum(S.sympify(x[k]) for x in sums.values()) for k in ("pole","barred_finite","hat_finite")))
        rho=S.expand(b+h)
        literal=S.expand(-rho/4)
        union=set().union(*(S.sympify(x["barred_finite"]).free_symbols for x in sums.values()))
        names=sorted(map(str,union))
        counts={key:sum(name.startswith(key) for name in names)
                for key in ("box_","triangle_","log_subset_","log_mu2")}
        assert counts["box_"]<=30 and counts["triangle_"]<=25 and counts["log_subset_"]<=15
        receipt.update({"pole":str(p),"ordinary_barred_finite":str(b),
                        "ordinary_explicit_hat_finite":str(h),"ordinary_finite":str(rho),
                        "ordinary_literal_bb":str(literal),
                        "nonzero_in_family_sums_before_final_cancellation":counts,
                        "remaining_scalar_symbols":sorted(map(str,b.free_symbols))})
        cancels=not (p or b.free_symbols or b.has(S.log))
        receipt["coefficientwise_nonlocal_cancellation"]=cancels
        receipt["matches_independent_marked"]=cancels and literal==targets[0]
    (OUT/"ward-summary.json").write_text(json.dumps(receipt,indent=1)+"\n")
    print(json.dumps({k:v for k,v in receipt.items() if k!="ordinary_families"},indent=1))
    if a.require_complete:assert receipt.get("matches_independent_marked"),receipt
if __name__=="__main__":main()
