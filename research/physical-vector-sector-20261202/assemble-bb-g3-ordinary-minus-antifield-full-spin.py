#!/usr/bin/env python3
"""Assemble all four physical Majorana rows of the ordinary t^2 g^3 probe."""
from collections import Counter
from pathlib import Path
from itertools import product
import argparse
import runpy
import json

import sympy as S

H=Path(__file__).resolve().parent

def read(p):
    return json.loads(p.read_text())

def spin_center():
    c=runpy.run_path(str(H.parents[1]/"stage25/conventions.py"))
    central=S.diag(-1,-1,1,1)
    cg=c["C4"]
    assert central.T*cg*central==cg
    assert all(central.inv()*g*central==-g for g in c["GAMMA"])
    assert central.inv()*c["G5"]*central==c["G5"]
    assert all(central*x==-x for x in (c["XI4"],c["XIV"]))
    # Doubled four-dimensional engineering dimensions of the exterior fields.
    parity=[]
    for vectors in (0,1):
        degree=(8+2-3-5-2*vectors)//2
        numerator_parity=(-1)**degree
        undotted_center_parity=(-1)**(2+vectors)
        dotted_center_parity=(-1)**(1+vectors)
        assert numerator_parity!=undotted_center_parity
        assert numerator_parity==dotted_center_parity
        parity.append({"exterior_vectors":vectors,"homogeneous_degree":degree,
                       "momentum_inversion_parity":numerator_parity,
                       "undotted_spin_center_parity":undotted_center_parity,
                       "dotted_spin_center_parity":dotted_center_parity})
    return {"actual_BMHV_spin_matrices_checked":True,"channels":parity}


def assemble(basedir=H/"out"):
    marked=read(basedir/"bb-g3-marked-minus-antifield-tensor.json")
    target=S.Matrix(4,4,list(map(S.sympify,marked["exterior_gluino_rows_vector_columns"])))
    undotted=read(basedir/"bb-g3-ordinary-minus-antifield-polarization-basis-undotted.json")["rows"]
    data=[]
    for g in (0,1):
        dotted=read(basedir/f"bb-g3-ordinary-minus-antifield-polarization-basis-geometry{g}.json")["rows"]
        items=dotted+[x for x in undotted if x["geometry"]==g]
        groups=Counter()
        assert len(items)==16
        rows={}
        p=items[0]["momenta"]
        for item in items:
            assert item["geometry"]==g and item["momenta"]==p
            i,j=item["gluino_spin"],item["vector_unit_component"]
            assert (i,j) not in rows
            ordinary=list(map(S.sympify,item["ordinary"]))
            independently_summed=[S.expand(sum(S.sympify(v[k]) for v in item["full_groups"].values())) for k in range(3)]
            assert independently_summed==ordinary
            pole,barred,hat=ordinary
            assert pole==0 and S.expand(barred+hat)==4*target[i,j]
            assert not (barred.free_symbols or hat.free_symbols or barred.has(S.log) or hat.has(S.log))
            if i<2:
                assert barred==hat==0
                for name,v in item["full_groups"].items():
                    groups[name]+=any(S.sympify(z) for z in v)
            rows[i,j]=ordinary
        assert set(rows)==set(product(range(4),repeat=2))
        matrices=[S.Matrix(4,4,lambda i,j:rows[i,j][k]/4) for k in range(3)]
        for m,scale in zip(matrices,(0,-S.Rational(2,5),S.Rational(7,5))):
            assert m==scale*target
        data.append({"momenta":p, "literal_pole_barred_hat_matrices":[[list(map(str,r)) for r in m.tolist()] for m in matrices],
                     "nonzero_undotted_matrix_entries_by_diagram_group":dict(sorted(groups.items()))})
    return {"spin_center":spin_center(),"exterior_colors":[1,2,3],"normalization":"t^2 g^3/(4 pi)^2",
            "ordered_exterior_fields":["gluino","minus gluino antifield","vector"],
            "exact_ordinary_assemblies":data}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--basedir",type=Path,default=H/"out")
    args=ap.parse_args()
    rec=assemble(args.basedir)
    (args.basedir/"bb-g3-ordinary-minus-antifield-full-spin.json").write_text(json.dumps(rec,indent=2)+"\n")
    for a in rec["exact_ordinary_assemblies"]:
        print(a["nonzero_undotted_matrix_entries_by_diagram_group"],flush=True)

if __name__=="__main__":main()
