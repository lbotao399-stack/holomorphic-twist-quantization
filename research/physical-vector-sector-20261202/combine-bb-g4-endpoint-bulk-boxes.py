#!/usr/bin/env python3
"""Compare the previously computed endpoint targets with independent bulk cuts."""
from collections import defaultdict
from pathlib import Path
import json
import sympy as S
d=Path(__file__).resolve().parent/"out"

def main():
    q=json.loads((d/"bb-g4-upper-endpoint-targets.json").read_text())
    want=q["bulk_cancellation_targets"]
    allowed=q["endpoint_possible_source_spectators"]
    z=S.Integer(0)
    totals=defaultdict(lambda:z)
    family={}
    for j in (1,2,3):
        for name in ("Euler","rigid"):
            p=d/f"bb-g4-bulk-endpoint-{j}-{name}"
            raw=json.loads(p.with_suffix(".box.json").read_text())
            d1={k:S.sympify(v) for k,v in raw.items()}
            for k,c in d1.items():
                assert k in allowed and j in allowed[k],(name,j,k)
                totals[k]+=c
            family[f"{j}-{name}"]=raw
    assert all(not q["full_upper_residual"][k] or S.sympify(q["full_upper_residual"][k])==0
               for k,v in allowed.items() if v==[0])
    residual={k:str(S.expand(totals[k]-S.sympify(v))) for k,v in want.items()}
    ans={"bulk_channels":family,"bulk_total":{k:str(S.expand(totals[k])) for k in want},
         "upper_and_bulk_residual":residual,"closed_endpoint_classes":sum(v=="0" for v in residual.values())}
    path=d/"bb-g4-endpoint-bulk-closure.json"
    path.write_text(json.dumps(ans,indent=1)+"\n")
    print("Residual",residual,flush=True)
    print("Exactly closed",ans["closed_endpoint_classes"],"of",len(want),flush=True)
    assert ans["closed_endpoint_classes"]==len(want)

if __name__=="__main__":main()
