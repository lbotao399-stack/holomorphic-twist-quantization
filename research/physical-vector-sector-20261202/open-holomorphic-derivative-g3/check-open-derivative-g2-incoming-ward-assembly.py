#!/usr/bin/env python3
"""Compare independently integrated incoming source graphs; no marked input."""
import json
from pathlib import Path

import sympy as S

HERE = Path(__file__).resolve().parent
LOG = S.Symbol("log_mu2")


def read(kind):
    return json.loads((HERE / "out" / f"open-relative-g2-incoming-{kind}.json").read_text())


def spin_components(t):
    return t[3]-S.I*t[0], t[1]-S.I*t[2]


def main():
    fields = read("two-vector")
    shifted = read("vector-antifield")
    gluino = read("gluino-antifield")
    rows = []
    for a, (f,c) in enumerate(zip(fields,shifted,strict=True)):
        g = gluino[a//2]
        p,q = g["momenta_antifield_then_vector"]
        v = g["vector_polarization"]
        spin = f["external_gaugino_component"]
        colors = g["colors_inputs_antifield_vector"]
        assert [q,p] == f["momenta"] and [p,q] == c["momenta_lambda_then_vector"]
        assert colors == c["colors_inputs_lambda_vector"] == [f["colors"][j] for j in (0,1,3,2)]
        assert v == f["vector_polarization"] == c["vector_polarization"]
        assert spin == c["lambda_component"]
        assert spin == a%2+2
        ap,_ = spin_components(p)
        b,b2 = spin_components(q)
        v1,v2 = spin_components(v)
        # Compare the new unsewn minus component with the separately
        # calculated general-color local Taylor/simplex residue.
        independent = S.I*(b2*v1-b*v2)*(63*ap-58*b)/12
        assert S.expand(S.sympify(g["unsewn"][1]["total"][0])-independent) == 0
        e = g["sewn"][str(spin)]
        unsewn = [list(map(S.sympify,r["total"])) for r in g["unsewn"]]
        l = list(map(S.sympify,e["term"]))
        ef = list(map(S.sympify,e["euler_spinor"]))
        assert l == [S.expand(sum(ef[j]*unsewn[j][k] for j in range(4))) for k in range(3)]
        w = list(map(S.sympify,f["linear_field_sewings_only"]))
        z = [0,S.sympify(c["paired_ordinary_finite"]),0]
        a2 = [S.expand(x+y+t) for x,y,t in zip(l,w,z)]
        # Require both independent subtotals to be nonzero before
        # checking the cancellation. The remaining logarithm must
        # have solely the gluino virtuality, not the vector or transfer.
        targets = [x for x in (w[1]+z[1]).free_symbols if x.name.startswith("triangle_")]
        triangle, = targets
        assert S.expand(l[1]).coeff(triangle) != 0
        assert not a2[1].coeff(triangle)
        scale = sum(i*i for i in p)
        residual = S.expand(a2[1]-a2[0]*(LOG-S.log(scale)))
        assert not residual.free_symbols and not residual.has(S.log)
        row = {"momenta_gluino_then_vector":[p,q],"colors_inputs_gluino_vector":colors,
               "dotted_component":spin-1,"vector_polarization":v,
               "nonzero_triangle_before_gluino_antifield":str(S.expand(w[1]+z[1]).coeff(triangle)),
               "gluino_antifield_triangle":str(l[1].coeff(triangle)),
               "incoming_pole":str(a2[0]),"only_log_virtuality":scale,"incoming_barred_rational":str(residual),
               "incoming_explicit_hat":str(a2[2]),"incoming_total_rational":str(S.expand(residual+a2[2]))}
        print(row,flush=True)
        rows.append(row)
    assert len(rows)==4
    (HERE/"out"/"open-relative-g2-incoming-ward-assembly.json").write_text(json.dumps(rows,indent=2)+"\n")


if __name__=="__main__":
    main()
