#!/usr/bin/env python3
"""Reconstruct all ordinary quartic field trace coefficients at the separated probe."""
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json

import sympy as S

H=Path(__file__).resolve().parent
C=SourceFileLoader("four_field_trace_basis",str(H/"audit-bb-higher-ordinary-color.py")).load_module()
OUT=H/"out/rank-four-separated"

def stringify(matrix):
    return [[str(S.expand(v)) for v in row] for row in matrix.tolist()]

def combine(root=OUT):
    matrix=S.Matrix([[C.trace(colors,w) for w in C.WORDS[4]] for colors in C.PROBES[4]])
    assert matrix==S.Matrix([[1,1,0],[0,1,1],[1,0,1]]) and matrix.det()==2
    inverse=matrix.inv()
    receipts=[]
    signed=[]
    families={}
    geometry=None
    pol=None
    for i,color in enumerate(C.PROBES[4]):
        p=(root if i==0 else root/"".join(map(str,color)))/"compact-trace-receipt.json"
        blob=p.read_bytes()
        rec=json.loads(blob)
        assert not rec["missing"] and rec["g_order"]==4
        assert rec["marked_used_to_compute_ordinary"] is False and tuple(rec["colors"])==color
        if i==0:geometry=rec["geometry"]; pol=rec["vector_polarizations"]
        assert rec["geometry"]==geometry and rec["vector_polarizations"]==pol
        amps=rec["ordinary_family_sums"]
        vals=[S.expand(sum(S.sympify(row[j]) for row in amps.values())) for j in range(3)]
        assert vals==list(map(S.sympify,rec["ordinary_pole_barred_finite_hat"]))
        assert vals[0]==0 and not vals[1].free_symbols
        assert S.expand(-(vals[1]+vals[2])/4)==S.sympify(rec["literal_finite"])
        signed.append(vals)
        for name,row in amps.items():
            families.setdefault(name,[]).append([S.sympify(x) for x in row])
        receipts.append({"colors":color,"ordinary_sha256":sha256(blob).hexdigest(),
                         "ordinary_pole_barred_finite_hat":list(map(str,vals)),"literal_finite":rec["literal_finite"],
                         "uncanceled_labels_in_individual_ordinary_family_sums":rec["nonlocal_labels_before_final_family_sum"]})
    mat={k:(inverse*S.Matrix(rows)).applyfunc(S.expand) for k,rows in families.items()}
    summed=sum(mat.values(),S.zeros(3)).applyfunc(S.expand)
    assert summed==inverse*S.Matrix(signed)
    assert all(r[0]==0 and not (r[1].free_symbols or r[1].has(S.log)) for r in summed.tolist())
    plain=(-summed[:,1]-summed[:,2])/4
    assert list(matrix*plain)==[S.sympify(r["literal_finite"]) for r in receipts]
    # Only after summing three ordinary probes, compare with independently
    # projected marked diagrams. This data never supplies an ordinary entry.
    independent=json.loads((root/"marked-traces.json").read_text())
    assert independent["vector_polarizations"]==pol
    for row,colors in zip(independent["marked_projections"],C.PROBES[4]):
        assert tuple(row["colors"])==colors
    marked=[S.sympify(r["literal_bb"]) for r in independent["marked_projections"]]
    assert list(matrix*plain)==marked
    terms=set().union(*(z.free_symbols for m in mat.values() for z in m))
    out={"geometry":geometry,"ordered_polarizations":pol,"trace_words":["CDEG","CDGE","CEDG"],
         "colors_in_matrix_row_order":C.PROBES[4],"matrix_determinant":int(matrix.det()),
         "color_trace_matrix":stringify(matrix),"ordinary_probe_receipts":receipts,
         "signed_ordinary_pole_barred_evanescent_per_trace":stringify(summed),
         "literal_tg4_over_4pi_squared_per_trace":list(map(str,plain)),
         "nonlocal_symbols_canceled_in_trace_basis":sorted(map(str,terms)),
         "signed_trace_amplitudes_by_ordinary_family":{k:stringify(m) for k,m in mat.items()},
         "direct_marked_used_only_after_ordinary_assembly":True}
    return out

if __name__=="__main__":
    data=combine()
    (OUT/"ordinary-field-trace-complete.json").write_text(json.dumps(data,indent=2)+"\n")
    print("Literal trace coefficients",data["literal_tg4_over_4pi_squared_per_trace"],flush=True)
