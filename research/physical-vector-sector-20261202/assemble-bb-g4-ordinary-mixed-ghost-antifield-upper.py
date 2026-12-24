#!/usr/bin/env python3
"""Assemble direct ordinary upper source packets, without using the marked target."""
from importlib.machinery import SourceFileLoader
from itertools import permutations
from pathlib import Path
import json

import sympy as S

H=Path(__file__).resolve().parent
B=SourceFileLoader("mixed_g4_upper",str(H/"check-bb-g4-ordinary-mixed-ghost-antifield-upper.py")).load_module()
F=B.F
def plus(a,b):return tuple(m+n for m,n in zip(a,b))

def run():
    parts={}
    for x in B.MODES:
        a=json.loads((B.BASE/f"{x}.result.json").read_text())
        assert a["source_partner"]==x and a["marked_used_as_input"] is False
        assert tuple(map(tuple,a["momenta"]))==B.P and tuple(a["colors"])==B.COL
        parts[x]=a["modes"]
    group=[S.expand(sum(S.sympify(m["pole_barred_finite_hat"][i])
                        for a in parts.values() for m in a.values())) for i in range(3)]
    boxes={z for a in parts.values() for v in a.values()
           for z in S.sympify(v["pole_barred_finite_hat"][1]).free_symbols
           if z.name.startswith("box_")}
    interior=set()
    endpoint=set()
    for perm in permutations(B.P):
        r=[(0,)*4]
        for a in perm:r.append(plus(r[-1],a))
        for j in range(5):
            loc=F.scalar_symbol(r[:j]+r[j+1:])
            (endpoint if j in (0,4) else interior).add(loc)
    assert not interior&endpoint and len(interior)==18 and len(endpoint)==12
    assert group[1].coeff(F.LOG)==group[0]
    assert boxes<=interior|endpoint
    out={"momenta":B.P,"vector_polarizations":B.V,"colors":B.COL,
         "marked_used_as_input":False,"packs":parts,
         "upper_pole_barred_finite_hat":list(map(str,group)),
         "box_tags_present_before_ordinary_upper_sum":sorted(map(str,boxes)),
         "box_tags_cancelled_in_sum":sorted(map(str,boxes-group[1].free_symbols)),
         "full_transfer_box_tags_left":sorted(map(str,group[1].free_symbols&interior)),
         "endpoint_box_tags_left":sorted(map(str,group[1].free_symbols&endpoint))}
    p=B.BASE/"complete-upper.json"
    p.write_text(json.dumps(out,indent=2)+"\n")
    print("Ordinary upper totals, pole and explicit evanescent",group[0],group[2],flush=True)
    print("Box tags before sum",len(boxes),"remaining",len(out["endpoint_box_tags_left"])+len(out["full_transfer_box_tags_left"]),flush=True)

if __name__=="__main__":run()
