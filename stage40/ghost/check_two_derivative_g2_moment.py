#!/usr/bin/env python3
"""Compare the completed g^2 cut sum to the independent simplex moment."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from math import factorial
from pathlib import Path
import json

import sympy as S

from graphs_two_derivatives import L

def main():
    p=ArgumentParser(description=__doc__)
    for n in ("raw","input","output"):p.add_argument(n,type=Path)
    a=p.parse_args()
    raw=a.input.read_bytes()
    data=json.loads(raw)
    assert data["direction"]==0
    graph_data=a.raw.read_bytes()
    assert data["source_sha256"]==sha256(graph_data).hexdigest()
    original=json.loads(graph_data)
    assert original["g_order"]==2 and original["directions"]==[0,0]
    P,Q,r,s=S.symbols("pp0_0 pp1_0 r_1 r_2")
    a0,a1,b0,b1=S.symbols("Lb0_0 Lb0_1 Lb1_0 Lb1_1")
    spin=a0*b1-a1*b0
    terms=S.Poly((r*P+(r+s)*Q)**2,r,s).terms()
    integrated=S.expand(sum(coeff*S.Rational(factorial(i)*factorial(j),factorial(i+j+2))
                            for (i,j),coeff in terms))
    ref=-4*spin*integrated
    direct=json.dumps([[["A","C","x0"],["B","D","x0"]],[]])
    exchange=json.dumps([[["A","D","x0"],["B","C","x0"]],[]])
    expected={direct:ref,exchange:ref.xreplace({P:Q,Q:P})}
    calc=data["physical_projected_sum"]
    assert set(calc)==set(expected)
    for key,val in expected.items():
        pole,fin=map(S.sympify,calc[key])
        assert pole==0 and S.expand(fin-val)==0,(key,fin,val)
    words=[]
    ext=[("L",0,"C"),("L",1,"D")]
    for j,channel,verts,records in original["rows"]:
        if not records:
            continue
        table=defaultdict(lambda:[S.S.Zero,S.S.Zero])
        for record in records.values():
            for color,coeff in record.items():
                for k,name in enumerate(("pole","fin")):
                    table[color][k]+=S.sympify(coeff[name])
        assert set(table)==set(expected)
        for color,v in table.items():
            pole,fin=(S.expand(2*S.I*L.bps_part(x,ext)) for x in v)
            assert pole==0 and S.expand(fin-(expected[color]/2 if channel=="operator" else 0))==0
        words.append([j,channel,verts,len(records)])
    assert [j for j,*_ in words]==[9,11,60,63]
    out={"scope":"Bare retained g^2 two-derivative cuts compared to the projected two-body simplex moment.",
         "input_sha256":sha256(raw).hexdigest(),
         "weighted_moment":str(4*integrated),
         "open_color_pole_and_finite_comparisons":4,
         "both_color_tensors_match":True,
         "unaggregated_sha256":sha256(graph_data).hexdigest(),
         "candidate_words":len(original["rows"]),
         "nonzero_unprojected_words":words,
         "wordwise_pole_and_finite_comparisons":4*len(words)}
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(out,flush=True)
if __name__=="__main__":
    main()
