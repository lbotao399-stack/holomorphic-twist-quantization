#!/usr/bin/env python3
"""Finite-action and direct completed-source terms in leading g^3 fff -> LV.

This extends the ordinary-pole cograph argument to independent barred and
hatted finite tensors.  It does not set (S_d,S_fin) to zero; the corresponding
double-insertion calculation is the separate two_loop_delta_counterterms
packet.  No finite source/partner normalization is inferred here.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "stage25"))
import conventions as original
from chiral_open_selfenergy import hats
from two_loop_bulk_forests import cograph_count


def certificate():
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        if not condition:
            raise AssertionError(name)

    def zero(name, matrix):
        for i in range(matrix.rows):
            for j in range(matrix.cols):
                check(f"{name}_{i}_{j}", sp.expand(matrix[i, j]) == 0)

    transform = sp.Matrix([
        [-sp.Rational(1, 2) * (original.SIG[nu][0, 0]*original.SIG[mu][0, 1]
                              - original.SIG[nu][0, 1]*original.SIG[mu][0, 0])
         for nu in range(4)] for mu in range(4)])
    k = sp.Matrix(sp.symbols("k0:4"))
    p = sp.Matrix(sp.symbols("p0:4"))
    source_vector = transform*k
    check("ordinary_BRST_derivative_of_original_linear_f_zero",
          sp.expand(k.dot(source_vector)) == 0)

    # Most general symmetric split-Lorentz quadratic vector kernel, with
    # independent coefficients in every barred/hatted block.
    vector_coefficients = sp.symbols("vector_a:7")
    matrix_records = []
    for n_hat in (1, 3):
        khat = sp.Matrix(sp.symbols(f"hat_k0:{n_hat}"))
        bar_square, hat_square = k.dot(k), khat.dot(khat)
        a, b, c, d, e, f, g = vector_coefficients
        vector_kernel = sp.zeros(4+n_hat)
        vector_kernel[:4, :4] = ((a*bar_square+b*hat_square)*sp.eye(4)+c*k*k.T)
        vector_kernel[:4, 4:] = d*k*khat.T
        vector_kernel[4:, :4] = d*khat*k.T
        vector_kernel[4:, 4:] = ((e*bar_square+f*hat_square)*sp.eye(n_hat)+g*khat*khat.T)
        extended_source = sp.Matrix.vstack(source_vector, sp.zeros(n_hat, 1))
        expected_vector = sp.Matrix.vstack((a*bar_square+b*hat_square)*source_vector,
                                           sp.zeros(n_hat, 1))
        zero(f"all_split_vector_kernel_blocks_hat{n_hat}", vector_kernel*extended_source-expected_vector)
        zero(f"nonlinear_Ef_mixed_vector_kernel_hat{n_hat}", vector_kernel[4:, :4]*source_vector)

        auxiliary = hats(n_hat)
        size = auxiliary[0].rows
        gamma = [sp.kronecker_product(matrix, sp.eye(size)) for matrix in original.GAMMA]
        gamma += [sp.kronecker_product(original.G5, matrix) for matrix in auxiliary]
        charge = sp.kronecker_product(original.C4, sp.eye(size))
        chirality = sp.kronecker_product(original.G5, sp.eye(size))
        row = charge[original.L_MINUS*size, :]
        dimension = 4*size
        z = sp.zeros(dimension)
        bar_slash = sum((gamma[j]*k[j] for j in range(4)), z)
        hat_slash = sum((gamma[4+j]*khat[j] for j in range(n_hat)), z)
        full_slash = bar_slash+hat_slash
        remaining_source = sum((gamma[j]*(transform*(p-k))[j] for j in range(4)), z)
        zero(f"literal_original_Ef_row_H_identity_hat{n_hat}", row*remaining_source)

        # These full matrix identities are independent of a terminal
        # spinor or a hatted trace and prove the result in formal d.
        bar_inserted = (hat_square-bar_square)*bar_slash-2*bar_square*hat_slash
        hat_inserted = (bar_square-hat_square)*hat_slash-2*hat_square*bar_slash
        zero(f"split_bar_kinetic_open_Clifford_identity_hat{n_hat}",
             full_slash*bar_slash*full_slash-bar_inserted)
        zero(f"split_hat_kinetic_open_Clifford_identity_hat{n_hat}",
             full_slash*hat_slash*full_slash-hat_inserted)

        inversion = {variable: -variable for variable in khat}

        def even_part(value):
            return (value+value.subs(inversion, simultaneous=True))/2

        for label, inserted in (("bar", bar_inserted), ("hat", hat_inserted)):
            sewn = row*hat_slash*inserted*remaining_source
            zero(f"finite_{label}_kinetic_full_even_hat_cograph_hat{n_hat}", even_part(sewn))

        # Also allow gamma_mu*gamma5 in the barred cubic tensor.  Its
        # Majorana admissibility need not be assumed for the zero.
        for label, right_factor in (("vector", sp.eye(dimension)), ("axial", chirality)):
            sewn = row*hat_slash*full_slash*remaining_source*right_factor
            zero(f"finite_LLV_{label}_full_even_hat_cograph_hat{n_hat}", even_part(sewn))

        # Direct antibrackets of the completed original source give a
        # barred or hatted kinetic row.  Both have a zero one-loop
        # physical cograph, even for an epsilon-dependent finite coefficient.
        for label, initial in (("barred_source_bracket", bar_slash),
                               ("hatted_source_bracket", hat_slash)):
            sewn = row*initial*full_slash*remaining_source
            zero(f"{label}_full_even_hat_cograph_hat{n_hat}", even_part(sewn))
        odd_before_integration = (row*hat_slash*bar_slash*remaining_source).applyfunc(sp.expand)
        check(f"odd_hat_branch_retained_nonzero_hat{n_hat}", any(entry != 0 for entry in odd_before_integration))
        matrix_records.append({"hat_dimension": n_hat, "open_spinor_size": dimension,
                               "hat_momentum_components": [str(item) for item in khat],
                               "finite_coefficients": "all independent; no bar/hat coefficient equality assumed"})

    # Counterterm valence and original field-species census.  The slot
    # matcher is the separately reviewed ordinary-bulk helper; all finite
    # tensors above are new and retain independent split coefficients.
    source = ("L", "V", "V")
    ordinary = {"LLV": ("L", "V", "L"), "VVV": ("V", "V", "V"),
                "ghostV": ("cb", "V", "c")}
    quadratic = {"LL": ("L", "L"), "VV": ("V", "V"), "ghost": ("cb", "c")}
    census = []
    for ct_name, ct in quadratic.items():
        for bulk_name, bulk in ordinary.items():
            counts = cograph_count([source, ct, bulk])
            if counts.get("source_fermion_internal"):
                check(f"finite_internal_Ef_cograph_species_{ct_name}_{bulk_name}",
                      ct_name in {"LL", "VV"} and bulk_name == "LLV")
            if ct_name == "ghost" or bulk_name == "ghostV":
                check(f"finite_ghost_action_has_no_1PI_cograph_{ct_name}_{bulk_name}", not counts)
            census.append({"source": "linear E_f f f", "finite_counterterm": ct_name,
                           "ordinary_vertex": bulk_name, "counts": counts})
    for name, fields in ordinary.items():
        counts = cograph_count([source, fields])
        if counts.get("source_fermion_internal"):
            check(f"finite_cubic_internal_Ef_type_{name}", name == "LLV")
        census.append({"source": "linear E_f f f", "finite_counterterm": name,
                       "ordinary_vertex": None, "counts": counts})
    for name, fields in quadratic.items():
        counts = cograph_count([("L", "V", "V", "V"), fields])
        check(f"finite_nonlinear_source_counterterm_type_{name}",
              not counts or name == "VV" and set(counts) == {"source_fermion_external"})
        census.append({"source": "one nonlinear factor", "finite_counterterm": name,
                       "ordinary_vertex": None, "counts": counts})

    # The other genuine action-principle family has Delta_0=L L L at
    # degree g.  A finite degree-g^2 two-point vertex uses the entire
    # remaining coupling budget and cannot connect it to f f f.
    for name, fields in quadratic.items():
        counts = cograph_count([("V", "V", "V"), ("L", "L", "L"), fields])
        check(f"Delta0_with_finite_quadratic_counterterm_has_no_1PI_cograph_{name}", not counts)
        census.append({"source": "f f f with Delta_0", "finite_counterterm": name,
                       "ordinary_vertex": None, "counts": counts})

    # A finite ordinary-BRST source term first begins with c V V V at
    # degree g^3, because H_mu(k) k_mu=0.  Its only possible rigid-ghost
    # conversion at this coupling degree is the original cbar-L mixing.
    # It has a source tadpole and a bridge, never a 1PI cograph.
    ghost_partner = cograph_count([("c", "V", "V", "V"), ("cb", "L")])
    check("finite_BRST_source_with_rigid_mixing_has_no_1PI_cograph", not ghost_partner)

    direct_antibrackets = [
        {"finite_bulk_term": "barred or hatted Majorana kinetic",
         "field_output_source": "derivative(Lambda) f f",
         "coupling_degree": 2, "remaining_loop": "one LLV bubble; the complete even-hat rows above vanish and odd rows integrate to zero"},
        {"finite_bulk_term": "V^ddagger QV",
         "field_output_source": "derivative(Lambda) f f and its nonlinear four-field terms",
         "coupling_degree": 2, "remaining_loop": "same barred kinetic row, or a scaleless source-only tadpole; b=rV=0 is sufficient but the bubble zero is stronger"},
        {"finite_bulk_term": "finite LambdaLambdaV interaction",
         "field_output_source": "Lambda V f f", "coupling_degree": 3,
         "remaining_loop": "source-only polynomial massless tadpole"},
        {"finite_bulk_term": "Lambda^ddagger QLambda or D^ddagger QD",
         "field_output_source": "none from the original f field/antifield factors",
         "reason": "no matching Lambda or D field in the source; differentiating a Lambda dependence leaves an antifield"},
        {"finite_bulk_term": "ordinary gauge-BRST antifield terms",
         "field_output_source": "linear derivative-ghost term zero; first possible field term c V V V at g^3",
         "remaining_loop": "rigid mixing cannot form a 1PI loop at this coupling degree"},
        {"finite_bulk_term": "nonminimal rigid-ghost mixing",
         "field_output_source": "cbar f f if a completed-source antifield is differentiated",
         "reason": "ordinary ghost vertices cannot turn it into a physical gaugino; a second rigid mixing has the wrong rigid-ghost degree"},
        {"finite_bulk_term": "two or more antifields",
         "field_output_source": "none", "reason": "one antibracket leaves at least one antifield; original propagators do not contract antifields"},
    ]
    # The original renormalizable theory has minimal loop-two bulk
    # coupling degrees 4,5,6 for two-, three-, four-field vertices.
    for valence in (2, 3, 4):
        check(f"two_loop_local_bulk_counterterm_above_target_valence{valence}",
              2*2+valence-2 > 3)
    check("quadratic_one_loop_counterterm_master_term_above_g3", 2+2 > 3)

    return {
        "scope": "Finite-action insertions and direct completed-source antibrackets in pure SYM fff -> Lambda,V at loop degree two and coupling degree g^3, original massless Feynman-gauge prescription",
        "matrix_realizations": matrix_records,
        "formal_dimension_proof": "The split slash identities follow from bar_slash^2=-bar(k)^2, hat_slash^2=-hat(k)^2 and their anticommutator zero. The proof does not interpolate in hat dimension.",
        "split_vector_kernel": "barbar=(a bar(k)^2+b hat(k)^2)delta+c bar(k)bar(k); barhat=d bar(k)hat(k); hathat=(e bar(k)^2+f hat(k)^2)delta+g hat(k)hat(k)",
        "cograph_census": census,
        "direct_completed_source_antibrackets": direct_antibrackets,
        "epsilon_scope": "Every proved tensor zero holds before a Laurent expansion, so regular positive-epsilon finite coefficients do not evade the zero.",
        "not_discarded": [
            "The separate double insertion (S_d,S_fin^(1)) with the original source; see two_loop_delta_counterterms for its tensor census and calculation",
            "Finite source and classical-partner changes, proper source/contact counterterms and lower-source recovery",
            "Higher coupling degrees, other source words, arbitrary derivatives and antifield output channels",
        ],
        "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    options = parser.parse_args()
    data = certificate()
    serialized = json.dumps(data, indent=2)+"\n"
    destination = Path(__file__).with_suffix(".json")
    if options.check:
        assert destination.read_text() == serialized, "certificate changed"
    else:
        destination.write_text(serialized)
    print(json.dumps({"check_count": data["check_count"], "all_checks_pass": data["all_checks_pass"]}, indent=2))
