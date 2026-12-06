#!/usr/bin/env python3
"""Sum independently reduced source terms in the plus-antifield Ward packet."""
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent/"out"
def get(name):
    return json.loads((H/f"bb-g2-ordinary-{name}.json").read_text())
aux=get("auxiliary-antifield-source")
vector=get("vector-antifield-curvature-summary")["projections"]
partner=get("plus-antifield-vector-variation")
euler=get("two-antifield-euler-sewing")["physical_projections"]
results=[]
for z in partner:
    p,q,s=z["gluino_momentum"],z["plus_antifield_momentum"],z["spin"]
    a=next(r for r in aux if r["momenta"]==[p,q] and r["spin_component"]==s)
    v=next(r for r in vector if r["momenta"]==[p,q] and r["spin"]==s and r["curvature_spin"]==0)
    t=next(i for i in euler if i["gluino_momentum"]==p and i["plus_antifield_momentum"]==q)
    e=next(r for r in t["euler_projected"] if r["gluino_spin"]==s)
    assert all(S.sympify(r["pole"])==S.sympify(r["explicit_hat_finite"])==0 for r in (*a["packets"], *t["ordinary"],v))
    assert S.sympify(z["pole"])==S.sympify(z["hat"])==0
    pieces=list(map(S.sympify,(a["ordinary_primitive_finite"],v["barred_finite"],z["barred_finite"],e["barred_finite"])))
    pieces[0]=-pieces[0]
    ans=S.expand(sum(pieces))
    assert all(pieces) and ans==0,(p,q,s,ans)
    results.append({"gluino_momentum":p,"plus_antifield_momentum":q,"spin":s,
                    "varied_auxiliary_antifield":str(pieces[0]),"varied_vector_antifield":str(pieces[1]),
                    "varied_vector":str(pieces[2]),"varied_gluino_antifield":str(pieces[3]),"sum":str(ans)})
assert len(results)==4
(H/"bb-g2-ordinary-plus-antifield-ward-finite.json").write_text(json.dumps(results,indent=1)+"\n")
