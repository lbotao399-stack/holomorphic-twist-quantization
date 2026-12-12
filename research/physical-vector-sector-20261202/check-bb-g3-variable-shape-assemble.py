#!/usr/bin/env python3
"""Assemble independent variable-shape upper, lower and bulk amplitudes."""
from collections import defaultdict
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
out=H/"out"
z=S.Symbol("z")
I=S.I
K=S.QQ_I.frac_field(z)
parse=lambda s:S.sympify(s,locals={"z":z})
get=lambda name:json.loads((out/("bb-g3-variable-shape-"+name+".json")).read_text())
P,F,V=defaultdict(lambda:K.zero),defaultdict(lambda:K.zero),defaultdict(lambda:K.zero)
def add(group,pole,barred,hat):
    P[group]+=K.from_sympy(pole)
    V[group]+=K.from_sympy(hat)
    for name,coef in barred.items():F[name]+=K.from_sympy(coef)

def unpack(row,relabel):
    p,expr,v=map(parse,row)
    expr=S.expand(expr.xreplace({sym:S.Symbol(name) for sym,name in relabel.items()}))
    tags=sorted(expr.free_symbols-{z},key=str)
    by={str(a):expr.coeff(a) for a in tags}
    r=S.cancel(expr-sum(a*by[str(a)] for a in tags))
    by["1"]=r
    return p,by,v

def main():
    upper=get("upper-full")
    assert len(upper)==7
    for packet,row in upper.items():
        add("upper",parse(row["pole"]),{t:parse(k) for t,k in row["barred"].items()},parse(row["hat_finite"]))
    lower=get("lower")["total"]
    d={S.Symbol("log_2"):"log_q",S.Symbol("log_5"):"log_p",
       S.Symbol("log_pr2"):"log_pr",S.Symbol("log_qr2"):"log_qr",
       S.Symbol("log_pqr2"):"log_pqr",S.Symbol("triangle_p_qr"):"triangle_p_pqr_qr",
       S.Symbol("triangle_pr_q"):"triangle_pqr_pr_q"}
    add("lower",*unpack(lower,d))
    moving=get("moving-bulk")["total"]
    d={S.log(5):"log_p",S.Symbol("log_pr2"):"log_pr",S.Symbol("log_r2"):"log_r",
       S.Symbol("triangle_pr"):"triangle_p_pr_r"}
    add("moving_bulk",*unpack(moving,d))
    fixed=get("fixed-bulk")
    v=-(z+2*I)
    fp=parse(fixed["vector_spectator_formula_normalized"][0])
    add("vector_spectator",*unpack([0,v*fp,0],
                {S.log(5):"log_p",S.log(2):"log_q",S.log(7):"log_pq",
                 S.Symbol("triangle_2_5_7"):"triangle_p_pq_q"}))
    g=parse(fixed["quadratic_bulk_pole_polarization_matrix"][1])
    add("quadratic_bulk",g,{"1":2*g,"log_mu2":g,"log_p":-g},S.S.Zero)
    pole=sum(P.values(),K.zero)
    hat=sum(V.values(),K.zero)
    finite={n:K.to_sympy(x) for n,x in F.items() if x}
    print("separate pole:",{n:K.to_sympy(x) for n,x in P.items()})
    print("separate explicit hat:",{n:K.to_sympy(x) for n,x in V.items()})
    print("ordinary finite",finite)
    assert pole==0 and set(finite)=={"1"},(pole,finite)
    actual=S.cancel((K.to_sympy(hat)+finite["1"])/4)
    # Independent marked graph receipt; not used in any ordinary sum.
    marked=json.loads((out/"bb-g3-marked-minus-antifield-tensor.json").read_text())
    want=parse(marked["exterior_gluino_rows_vector_columns"][9])
    assert actual==want==5*I/4
    receipt={
        "polarization":"gluino_dot1 / minus antifield / Cartesian V1",
        "pole":str(K.to_sympy(pole)),
        "barred_finite":str(finite["1"]),
        "explicit_evanescent_finite":str(K.to_sympy(hat)),
        "literal_bb":str(actual),
        "cancelled_nonlocal_labels":sorted(n for n,v in F.items() if n!="1" and not v),
        "group_pole":{n:str(K.to_sympy(x)) for n,x in P.items()},
        "group_explicit_evanescent":{n:str(K.to_sympy(x)) for n,x in V.items()},
        "independent_marked_result":str(want),
    }
    (out/"bb-g3-variable-shape-complete-ordinary.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("Literal",actual)

if __name__=="__main__":main()
