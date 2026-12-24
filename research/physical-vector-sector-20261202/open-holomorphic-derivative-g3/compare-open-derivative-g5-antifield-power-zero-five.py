#!/usr/bin/env python3
"""Add the distinct endpoint-free five-propagator subtotal to the known Ward sum."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
F=load("combine-open-derivative-g5-gluino-pair-and-previous-linear")
T=load("check-open-derivative-g5-transfer-master-labels")

def main():
    p=ArgumentParser()
    for n in ('previous','additional','out','support'):p.add_argument(n,type=Path)
    a=p.parse_args()
    u=json.loads(a.previous.read_text())
    d=json.loads(a.additional.read_text())["results"]["finite_channel_total"]
    assert S.sympify(d["signed_pole"])==S.sympify(d["signed_explicit_hat_finite"])==0
    z,r=F.decode(d)
    if "ordinary_linear_antifield_power_zero_five" in u["included"]:
        raise ValueError("Packet already included")
    e,t=F.decode(u["signed_exact_mu2_1_including_hat"])
    s=S.expand(z+e)
    out={k:v for k,v in u.items() if k in ("literal_pole","literal_explicit_hat_finite")}
    out["included"]=[*u["included"],"ordinary_linear_antifield_power_zero_five"]
    out["signed_exact_mu2_1_including_hat"]=F.export(s,{**t,**r})
    a.out.write_text(json.dumps(out,separators=(',',':'))+'\n')
    labels=T.census(T.PRIMARY)["scalar_labels"]
    q={}
    for n,k in ((4,"box"),(3,"triangle")):
        h=labels[n]
        old={x.name for x in e.free_symbols if x.name.startswith(k+"_")}
        new={x.name for x in s.free_symbols if x.name.startswith(k+"_")}
        added={x.name for x in z.free_symbols if x.name.startswith(k+"_")}
        q[k]={}
        for mark,l in [("all",old|new|added),("true_only",set(h["true_only"])),("proper_only",set(h["proper_only"]))]:
            q[k][mark]={"before":len(l&old),"after":len(l&new),"packet":len(l&added),
                        "canceled":sorted(l&old-new),"introduced":sorted(l&new-old),
                        "changed_still_live":len(l&old&new&added)}
    a.support.write_text(json.dumps(q,indent=2)+'\n')
    print(q,flush=True)

if __name__=="__main__":main()
