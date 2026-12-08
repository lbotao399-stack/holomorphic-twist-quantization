#!/usr/bin/env python3
"""Collect the separately integrated second-probe amplitudes; no finite fits."""
from pathlib import Path
from importlib.machinery import SourceFileLoader
import json
import sympy as S
import numpy as np

H=Path(__file__).resolve().parent
OUT=H/"out"
def load(n):return SourceFileLoader(n,str(H/f"{n}.py")).load_module()
def read(n,tag=""):
    return json.loads((OUT/f"open-relative-g3-second-probe{tag}{n}.json").read_text())

def main():
    primary=read("")
    upper=read("-upper")
    lower=read("-lower")
    bulk=read("-bulk")
    T=load("replay-open-derivative-g3-second-probe-hats")
    hats=read("-hats")
    fields=("pole","barred_finite","explicit_hat_finite")
    triples=lambda x:[S.sympify(x[k]) for k in fields]
    for k,v in hats.items():
        assert v["pole"]==upper[k]["pole"]
    families={k:[(-1 if k.startswith("outgoing") else 1)*v for v in triples(r)] for k,r in primary["family"].items()}
    families.update({k:triples(r|hats[k]) for k,r in upper.items()})
    up=[S.expand(sum(row[j] for row in families.values())) for j in range(3)]
    assert not any(str(s).startswith("box_") for s in up[1].free_symbols)
    lo=triples(lower["total"])
    bo=list(map(S.sympify,bulk["subtotal"]))
    sums=[S.expand(x+y+z) for x,y,z in zip(up,lo,bo)]
    assert sums[0]==0 and not sums[1].free_symbols and not sums[1].has(S.log),sums
    raw=S.expand(sums[1]+sums[2])
    marked=T.R.marked_projection()
    assert raw==marked,(raw,marked,sums)
    # Derive the action pole counterterm from the physical vertices.
    # The strictly barred projection and vanishing restoring-action
    # direct bracket are the same as for the first probe.
    B=load("replay-open-derivative-g3-second-probe-bulk").B
    l,v,w=map(np.array,primary["polarizations"])
    A,J,G,V,W=primary["colors"]
    t=B.M.gaugino_gluon().terms[0].tensor
    se=S.sympify(bulk["sew"][0])
    e=B.N.C.OUT.O.eps((J,W,G))
    euler=S.expand(se*B.L.num(((t[1,:,:]+t[:,:,1].T)@l)@w)*e)
    action={
        "rigid quadratic":-2*sum(S.sympify(x) for x in bulk["tree_V"].values()),
        "Euler quadratic":-2*sum(S.sympify(x) for x in bulk["tree_D"].values()),
        "Euler cubic":-4*euler,
        "rigid cubic":S.S.Zero,
    }
    action_sum=S.expand(sum(action.values()))
    assert action_sum+bo[0]==0
    ptout=-sum(x[0] for k,x in families.items() if k.startswith("outgoing"))
    ptin=S.expand(lo[0]+sum(x[0] for k,x in families.items() if not k.startswith("outgoing")))
    assert S.expand(action_sum-ptin+ptout)==0
    receipt=dict(projected_counterterms=dict(incoming=str(-ptin),outgoing=str(ptout),
                   action={k:str(S.expand(x)) for k,x in action.items()},total="0"),
                 probe={k:primary[k] for k in ("colors","momenta","polarizations")},
                 upper_minus_outgoing=list(map(str,up)),lower=list(map(str,lo)),bulk=list(map(str,bo)),
                 signed_families={k:list(map(str,v)) for k,v in families.items()},
                 separate_pole_barred_hat=list(map(str,sums)),
                 bare_ordinary_finite=str(raw),independent_marked_finite=str(marked),
                 literal_relative_two_b=str(S.expand(-raw/4)),
                 projected_s1_literal_two_b=str(S.expand(-raw/4)))
    (OUT/"open-relative-g3-second-probe-assembly.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt,indent=2),flush=True)
if __name__=="__main__":
    main()
