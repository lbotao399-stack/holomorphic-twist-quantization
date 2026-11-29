#!/usr/bin/env python3
"""Compare separately derived complete two-gaugino source tensors.

The DR amplitude program does not import this file or the heat-kernel
output.  This comparison uses the literal Stage23 raw coefficient and its
explicitly checked BRST representative correction.  It does not substitute
momentum-dependent external spinors or discard any original spinor index.
"""
import hashlib
import itertools
import json
from pathlib import Path
import sys

import sympy as sp

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/"stage25"))
import conventions as CV


def main():
    dr_path=HERE/"matter_konishi_residue.json"
    hk_path=ROOT/"stage23"/"manuscript_konishi.json"
    dr=json.loads(dr_path.read_text())
    hk=json.loads(hk_path.read_text())
    physical=hk["physical_coefficient"]
    raw=sp.sympify(physical["total_BV_two_background_coefficient_multiplying_g2_over_16pi2_tr_partial_c_lambda"])
    restored=sp.sympify(physical["Noether_contribution_after_BRST_correction_multiplying_g2_over_16pi2_tr_lambda_lambda"])
    assert restored==2*raw
    assert physical["raw_tensor_identity_exact"] and physical["Q_exact_primitive_identity_exact"]
    assert physical["ordinary_ghost_degree_split_exact"]
    checks=[]
    # Physical source normalization fixes the entire primitive coefficient:
    # Q V_(+ dot a)=partial_(+ dot a)c-2 barlambda_dot a.
    for dot,j in itertools.product(range(2),range(4)):
        value=sp.simplify(sum(CV.SIG[mu][0,dot]*sp.I*(CV.XI4.T*CV.C4*CV.GAMMA[mu])[j]
                              for mu in range(4)))
        assert value==-2*int(j==2+dot)
        checks.append({"primitive_vector_dotted_index":dot,"original_gaugino_index":j,
                       "coefficient":str(value)})
    result=dr["results"]["(0, True)"]
    assert result["all_poles_zero"]
    assert len(result["residues"])==1
    residue=result["residues"][0]
    assert residue["colour_tensor"]==[[["C","x0","x1"],["D","x0","x1"]],[]]
    matches=[]
    for j,k in itertools.product(range(4),repeat=2):
        actual=sp.sqrt(2)*sp.sympify(residue["finite"][4*j+k])
        expected=2*restored*CV.EPS_UP[j-2,k-2] if j>=2 and k>=2 else sp.Integer(0)
        assert sp.expand(actual-expected)==0,(j,k,actual,expected)
        matches.append({"original_external_spinor_indices":[j,k],
                        "dimensional_regularization":str(actual),"heat_kernel_after_BRST_correction":str(expected)})
    # Identical external fermions: the amputated second derivative is twice
    # the local quadratic density.  The original R trace equals F_Cxy F_Dxy
    # for t_A=i rho_A, not its negative.
    density=sp.simplify(sp.sqrt(2)*sp.sympify(residue["finite"][11])/2)
    assert density==restored
    report={"title":"Full-spinor comparison of the adjoint Konishi two-gaugino coefficient",
            "raw_heat_kernel_BV_coefficient":str(raw),
            "heat_kernel_Noether_coefficient_after_explicit_BRST_correction":str(restored),
            "dimensional_regularization_density_coefficient":str(density),
            "common_units":"g^2/(16*pi^2)*tr_R(barlambda_dot_a barlambda^dot_a)",
            "primitive":"s4 tr_R(V_(+ dot a) barlambda^dot_a) = tr_R((partial_(+ dot a)c) barlambda^dot_a)-2 tr_R(barlambda_dot_a barlambda^dot_a)",
            "exact_primitive_checks":checks,"full_original_spinor_tensor_comparison":matches,
            "all_pass":True,"external_spinor_components_discarded":0,
            "scope":"The complete two-gaugino channel for the adjoint W=0 source in the gauge-preserving prescription; no full matter-pair or nonzero-superpotential claim",
            "sha256_inputs":{str(path.relative_to(ROOT)):hashlib.sha256(path.read_bytes()).hexdigest()
                             for path in (dr_path,hk_path,ROOT/"stage25"/"conventions.py")}}
    (HERE/"matter_konishi_compare.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps({"exact_primitive_checks":len(checks),"original_spinor_entries_compared":len(matches),
                      "density_coefficient":str(density),"all_pass":True},indent=2))


if __name__=="__main__":
    main()
