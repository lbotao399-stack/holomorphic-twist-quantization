#!/usr/bin/env python3
"""The additional incoming source rows at the independently chosen g^3 probe."""
import json
from pathlib import Path
from importlib.machinery import SourceFileLoader
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/f"{n}.py")).load_module()
P=load("replay-open-derivative-g3-second-probe")
U=load("replay-open-derivative-g3-additional-upper")
U.G.COLOR,U.G.MOM,U.G.POL=P.PROBES["second"]
families={}
for name in U.FAMILIES:
    row=U.run(name,None) # no receipt from the original probe is used
    masters={S.Symbol(k):P.master(tuple(map(tuple,v))) for k,v in row["scalar_master_routes"].items()}
    audit={"barred_finite":row["barred_finite"],"records":{"all":row["records"]}}
    for record in row["records"]:
        record["barred_finite"]=record["finite"]
    row["validation"]=P.validate(audit,masters)
    print(name, "independent validation",row["validation"],flush=True)
    families[name]=row
out=H/"out/open-relative-g3-second-probe-upper.json"
out.write_text(json.dumps(families,indent=2)+"\n")
