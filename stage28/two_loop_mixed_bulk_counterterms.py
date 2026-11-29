#!/usr/bin/env python3
"""Bulk counterterm gate for leading ff barlambda -> Lambda Lambda.

All field-species counts are new for this mixed source.  Tensor reductions
retain the full open Clifford row.  The one nonzero finite-restoring
topology is paired with its ordinary source pole before epsilon -> 0.
The complete ordinary source/partner matching is a separate theorem.
"""
from __future__ import annotations

import argparse
from collections import Counter
import itertools
import json
from pathlib import Path

import sympy as sp

import two_loop_primitive as P
from chiral_open_selfenergy import hats
from two_loop_delta_counterterms import gaussian_barred

HERE = Path(__file__).resolve().parent


def matchings(slots, fields):
    if not slots:
        yield []
        return
    first, rest = slots[0], slots[1:]
    for index, second in enumerate(rest):
        a, b = fields[first], fields[second]
        if not (a == b and a in ("L", "V", "D") or {a, b} == {"c", "cb"}):
            continue
        for tail in matchings(rest[:index] + rest[index+1:], fields):
            yield [(first, second)] + tail


def connected(vertices, lines, omitted=None):
    adjacency = {vertex: set() for vertex in range(vertices)}
    for index, (first, second) in enumerate(lines):
        if index != omitted:
            adjacency[first[0]].add(second[0])
            adjacency[second[0]].add(first[0])
    reached, waiting = {0}, [0]
    while waiting:
        for vertex in adjacency[waiting.pop()]:
            if vertex not in reached:
                reached.add(vertex)
                waiting.append(vertex)
    return len(reached) == vertices


def census(vertices):
    """Ordered original external Lambda^C, Lambda^D slots, one loop."""
    fields = {(vertex, slot): field for vertex, row in enumerate(vertices)
              for slot, field in enumerate(row)}
    result = Counter()
    fermions = [slot for slot, field in fields.items() if field == "L"]
    for first, second in itertools.permutations(fermions, 2):
        for lines in matchings([slot for slot in fields if slot not in (first, second)], fields):
            if len(lines) - len(vertices) + 1 != 1:
                continue
            if not connected(len(vertices), lines):
                continue
            if not all(connected(len(vertices), lines, index) for index in range(len(lines))):
                continue
            result[(first, second)] += 1
    return dict(sorted(result.items()))


def sparse(matrix):
    return {"shape": list(matrix.shape), "unlisted_entries": "0",
            "entries": [[i, j, str(sp.expand(matrix[i, j]))]
                        for i, j in itertools.product(range(matrix.rows), range(matrix.cols))
                        if sp.expand(matrix[i, j]) != 0]}


def certificate():
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name

    def zero(name, matrix):
        for i, j in itertools.product(range(matrix.rows), range(matrix.cols)):
            check(f"{name}_{i}_{j}", sp.expand(matrix[i, j]) == 0)

    quadratic = {"LL": ("L", "L"), "VV": ("V", "V"),
                 "ghost": ("cb", "c"), "auxiliary": ("D", "D")}
    cubic = {"LLV": ("L", "V", "L"), "VVV": ("V", "V", "V"),
             "ghostV": ("cb", "V", "c")}
    census_rows = []

    def count(label, vertices):
        result = census(vertices)
        census_rows.append({"family": label, "vertices": vertices,
                            "ordered_external_locations": [
                                {"locations": key, "attachments": value}
                                for key, value in result.items()],
                            "total_attachments": sum(result.values())})
        return result

    # E_lin has ordered fields (Lambda_Ef, V_f, barlambda).
    for quadratic_name, quadratic_fields in quadratic.items():
        for cubic_name, cubic_fields in cubic.items():
            result = count("E_linear_"+quadratic_name+"_"+cubic_name,
                           [("L", "V", "L"), quadratic_fields, cubic_fields])
            allowed = quadratic_name in ("LL", "VV") and cubic_name == "LLV"
            check("ordinary_action_species_"+quadratic_name+"_"+cubic_name,
                  bool(result) == allowed)
            if allowed:
                check("ordinary_action_count_"+quadratic_name, sum(result.values()) == 16)
                check("ordinary_action_exactly_one_source_fermion_external_"+quadratic_name,
                      all(sum(slot[0] == 0 for slot in key) == 1 for key in result))
    for name, fields in cubic.items():
        result = count("E_linear_cubic_counterterm_"+name,
                       [("L", "V", "L"), fields])
        check("ordinary_cubic_species_"+name, bool(result) == (name == "LLV"))
        if result:
            check("ordinary_cubic_count", sum(result.values()) == 8)
            check("ordinary_cubic_one_source_fermion_external",
                  all(sum(slot[0] == 0 for slot in key) == 1 for key in result))
    for source_name, source_fields in (("f_nonlinear", ("L", "V", "V", "L")),
                                      ("Ef_nonlinear", ("V", "L", "V", "L"))):
        for name, fields in quadratic.items():
            result = count(source_name+"_quadratic_"+name, [source_fields, fields])
            check("nonlinear_species_"+source_name+"_"+name,
                  bool(result) == (name == "VV"))
            if result:
                check("nonlinear_both_source_fermions_external_"+source_name,
                      all(all(slot[0] == 0 for slot in key) for key in result))
                check("nonlinear_count_"+source_name, sum(result.values()) == 4)
    for name, fields in quadratic.items():
        result = count("Delta0_finite_action_"+name,
                       [("V", "V", "L"), ("L", "L", "L"), fields])
        check("Delta0_no_ordinary_finite_action_graph_"+name, not result)

    # Delta_ct has the original rigid ghost.  At leading g^3 every
    # compatible graph has the *original barred source gaugino external*.
    for breaking_name, breaking in (("VL", ("V", "L")), ("DL", ("D", "L"))):
        for name, fields in cubic.items():
            result = count("Delta_ct_quadratic_"+breaking_name+"_"+name,
                           [("V", "V", "L"), breaking, fields])
            allowed = breaking_name == "VL" and name == "LLV"
            check("Delta_ct_quadratic_species_"+breaking_name+"_"+name,
                  bool(result) == allowed)
            if result:
                check("Delta_ct_quadratic_original_barred_source_external",
                      all((0, 2) in key for key in result))
                check("Delta_ct_quadratic_count", sum(result.values()) == 8)
    for name, fields in (("VVL", ("V", "V", "L")), ("DVL", ("D", "V", "L")),
                         ("LLL", ("L", "L", "L")), ("ghost_pair_L", ("cb", "c", "L"))):
        result = count("Delta_ct_cubic_"+name, [("V", "V", "L"), fields])
        check("Delta_ct_cubic_species_"+name, bool(result) == (name == "VVL"))
        if result:
            check("Delta_ct_cubic_original_barred_source_external",
                  all((0, 2) in key for key in result))
            check("Delta_ct_cubic_count", sum(result.values()) == 4)
    for name, fields in (("VL", ("V", "L")), ("DL", ("D", "L"))):
        result = count("Delta_ct_nonlinear_f_"+name, [("V", "V", "V", "L"), fields])
        check("Delta_ct_nonlinear_source_no_graph_"+name, not result)

    # Direct source bracket: two possible external source fermions must
    # NOT both be assigned zero. The varied f external is nonzero.
    result = count("direct_source_derivative_L_f_barlambda_with_gg",
                   [("L", "V", "L"), ("L", "V", "L")])
    check("direct_source_both_topologies_present",
          {next(slot[1] for slot in key if slot[0] == 0) for key in result} == {0, 2})
    for label, fields in (("interaction_bracket", ("L", "V", "V", "L")),
                          ("nonlinear_f_bracket", ("L", "V", "V", "L"))):
        result = count(label+"_source_tadpole", [fields])
        check(label+"_only_two_external_source_fermions",
              set(result) == {((0, 0), (0, 3)), ((0, 3), (0, 0))})
    result = count("ordinary_gauge_BRST_with_rigid_mixing",
                   [("c", "V", "V", "L"), ("cb", "L")])
    check("ordinary_gauge_BRST_no_1PI_graph", not result)

    p = sp.Matrix(sp.symbols("p0:4"))
    k = sp.Matrix(sp.symbols("k0:4"))
    transform = P.TRANSFORM_SYMPY
    H = lambda vector: transform*vector
    check("source_transversality", sp.expand(k.dot(H(k))) == 0)
    zero("source_null_transform", transform.T*transform)
    zero("source_transform_square", transform*transform)

    open_records = []
    for count_hat in (1, 3):
        auxiliary = hats(count_hat)
        size = auxiliary[0].rows
        dimension = 4*size
        gamma = [sp.kronecker_product(g, sp.eye(size)) for g in P.cv.GAMMA]
        gamma += [sp.kronecker_product(P.cv.G5, g) for g in auxiliary]
        charge = sp.kronecker_product(P.cv.C4, sp.eye(size))
        chirality = sp.kronecker_product(P.cv.G5, sp.eye(size))
        row = charge[P.cv.L_MINUS*size, :]
        xi = sp.kronecker_product(P.cv.XI4, sp.eye(size)[:, 0])
        kh = sp.Matrix(sp.symbols(f"hat_k0:{count_hat}"))
        z = sp.zeros(dimension)
        bar = sum((gamma[mu]*k[mu] for mu in range(4)), z)
        hat = sum((gamma[4+m]*kh[m] for m in range(count_hat)), z)
        full = bar+hat
        first_f = sum((gamma[mu]*H(k)[mu] for mu in range(4)), z)
        last_f = sum((gamma[mu]*H(p-k)[mu] for mu in range(4)), z)
        inversion = {variable: -variable for variable in kh}
        even = lambda matrix: ((matrix+matrix.subs(inversion, simultaneous=True))/2).applyfunc(sp.expand)
        zero(f"full_source_row_H_hat{count_hat}", row*last_f)

        # Full finite fermion kinetic class. A barred gamma5 kinetic
        # matrix is antisymmetric, hence its local Majorana derivative
        # action is a total derivative. Hatted gamma5 is allowed here.
        for mu in range(4):
            axial = charge*gamma[mu]*chirality
            zero(f"barred_axial_kinetic_antisymmetric_hat{count_hat}_{mu}", axial+axial.T)
        for label, insertion in (("bar", bar), ("hat", hat), ("hat_axial", hat*chirality)):
            zero(f"finite_action_kinetic_even_hat{count_hat}_{label}",
                 even(row*hat*full*insertion*full*last_f))
        for label, right in (("vector", sp.eye(dimension)), ("axial", chirality)):
            zero(f"finite_action_vertex_even_hat{count_hat}_{label}",
                 even(row*hat*full*last_f*right))
        for label, initial in (("bar", bar), ("hat", hat), ("hat_axial", hat*chirality)):
            zero(f"direct_source_internal_varied_f_even_hat{count_hat}_{label}",
                 even(row*initial*full*last_f))
        check(f"odd_hat_branch_not_deleted_{count_hat}",
              any(sp.expand(value) != 0 for value in row*hat*bar*last_f))

        # General split-rotation-covariant symmetric vector kernel.
        coefficients = sp.symbols("vector_a:7")
        a, b, c, d, e, f, g = coefficients
        kernel = sp.zeros(4+count_hat)
        kernel[:4, :4] = (a*k.dot(k)+b*kh.dot(kh))*sp.eye(4)+c*k*k.T
        kernel[:4, 4:] = d*k*kh.T
        kernel[4:, :4] = d*kh*k.T
        kernel[4:, 4:] = (e*k.dot(k)+f*kh.dot(kh))*sp.eye(count_hat)+g*kh*kh.T
        extended_H = sp.Matrix.vstack(H(k), sp.zeros(count_hat, 1))
        expected_H = sp.Matrix.vstack((a*k.dot(k)+b*kh.dot(kh))*H(k), sp.zeros(count_hat, 1))
        zero(f"all_split_vector_counterterm_blocks_hat{count_hat}", kernel*extended_H-expected_H)
        zero(f"nonlinear_Ef_mixed_vector_counterterm_hat{count_hat}", kernel[4:, :4]*H(k))

        # The complete quadratic breaking basis after its vector attaches
        # to f. Terms k.H(k) vanish; gamma5 partners use the fixed Xi.
        breaking_basis = (("bar_square", first_f*k.dot(k)),
                          ("hat_square", first_f*kh.dot(kh)),
                          ("longitudinal_bar", bar*k.dot(H(k))),
                          ("longitudinal_hat", hat*k.dot(H(k))),
                          ("mixed", first_f*bar*hat),
                          ("auxiliary_mass", first_f*sp.Symbol("mass_squared")))
        for label, numerator in breaking_basis:
            zero(f"Delta_ct_quadratic_even_hat{count_hat}_{label}",
                 even(xi.T*charge*numerator*full*last_f))

        # A possible finite gaugino-antifield Q Lambda term acts on the
        # original barred source gaugino. Rank1/rank2 hatted bilinears of
        # its two commuting constant spinors vanish before integration.
        for dotted in (0, 1):
            physical_row = sp.eye(dimension)[(2+dotted)*size, :]
            zero(f"Qbarlambda_auxiliary_hat{count_hat}_{dotted}", physical_row*xi)
            for mu, nu in itertools.combinations(range(4+count_hat), 2):
                matrix = (gamma[mu]*gamma[nu]-gamma[nu]*gamma[mu])/4
                zero(f"Qbarlambda_all_curvature_hat{count_hat}_{dotted}_{mu}_{nu}",
                     physical_row*matrix*xi)
        # The formal arbitrary-hat-rank argument uses these transpose
        # signs, not interpolation in the displayed realizations.
        for m in range(count_hat):
            check(f"constant_hat_rank1_antisymmetric_{count_hat}_{m}", auxiliary[m].T == -auxiliary[m])
            for n in range(m):
                exterior = (auxiliary[m]*auxiliary[n]-auxiliary[n]*auxiliary[m])/2
                check(f"constant_hat_rank2_antisymmetric_{count_hat}_{m}_{n}", exterior.T == -exterior)
        open_records.append({"hat_dimension": count_hat, "open_output_spinors": dimension,
                             "independent_hatted_kinetics": ["hat_slash", "hat_slash*gamma5"],
                             "physical_external_hat_momenta": "zero only on the external varied-f leg"})

    # Independently repeat every cubic breaking tensor's Gaussian
    # reduction. Its original barred source gaugino is an untouched
    # spectator by the exact new mixed species census above.
    parameter, covariance = sp.symbols("parameter covariance")
    centered = sp.symbols("centered0:4")
    kg = sp.Matrix(centered)+parameter*p
    qg = -sp.Matrix(centered)+(1-parameter)*p
    hk, hq = H(kg), H(qg)
    slash = P.slash_sympy
    cubic_basis = [
        ("gamma_mu_k_nu", slash(hk)*kg.dot(hq)),
        ("gamma_mu_q_nu", slash(hk)*qg.dot(hq)),
        ("gamma_nu_k_mu", slash(hq)*kg.dot(hk)),
        ("gamma_nu_q_mu", slash(hq)*qg.dot(hk)),
        ("delta_mu_nu_slash_k", hk.dot(hq)*slash(kg)),
        ("delta_mu_nu_slash_q", hk.dot(hq)*slash(qg)),
    ]
    for label, vector in (("k", kg), ("q", qg)):
        cubic_basis.append(("rank3_"+label,
                            slash(hk)*slash(hq)*slash(vector)+hk.dot(hq)*slash(vector)
                            -hk.dot(vector)*slash(hq)+hq.dot(vector)*slash(hk)))
    for label, numerator in cubic_basis:
        average = numerator.applyfunc(lambda value: gaussian_barred(value, centered, covariance))
        zero("Delta_ct_cubic_full_matrix_"+label, average)
    # Hatted-derivative cubic words contain one hatted loop momentum,
    # no other hatted momentum, and physical external momenta. They
    # are odd as full matrices; no terminal odd-word rule is used.
    hat_coordinate = sp.Symbol("hat_loop_component")
    odd_cubic = hat_coordinate*slash(H(k))*slash(H(p-k))*P.cv.G5
    check("Delta_ct_cubic_open_hat_numerator_is_not_zero", any(sp.expand(value) != 0 for value in odd_cubic))
    zero("Delta_ct_cubic_odd_integrated_branch", odd_cubic+odd_cubic.subs(hat_coordinate, -hat_coordinate))

    # Nonzero direct source cograph, all original output entries and both
    # input dotted indices. Its pole is cancelled BEFORE a positive-
    # epsilon finite restoring coefficient is allowed to tend to zero.
    v = sp.Matrix(sp.symbols("v0:4"))
    eom_row = (sp.I*P.cv.C4[P.cv.L_MINUS, :]*slash(p)).applyfunc(sp.expand)
    xi_row = P.cv.XI4.T*P.cv.C4
    q_vector = [sp.I*xi_row*P.cv.GAMMA[mu] for mu in range(4)]
    q_f = sum((H(p)[mu]*q_vector[mu] for mu in range(4)), sp.zeros(1, 4))
    zero("rV_direct_source_sign_is_minus_kinetic", q_f+eom_row)

    epsilon = sp.Symbol("epsilon")
    a0, a1, a2 = sp.symbols("finite_coefficient0 finite_coefficient1 finite_coefficient2")
    logarithm = sp.Symbol("log_v2_over_mu2")
    bubble_pole = sp.Rational(1, 6)
    bubble_finite = sp.Rational(5, 18)-logarithm/6
    regular = a0+a1*epsilon+a2*epsilon**2
    bare = regular*(bubble_pole/epsilon+bubble_finite)
    contact = -regular*bubble_pole/epsilon
    finite_bare = sp.expand(bare).coeff(epsilon, 0)
    finite_contact = sp.expand(contact).coeff(epsilon, 0)
    check("positive_epsilon_bare_cograph_has_nonzero_finite_residue",
          sp.expand(finite_bare-a0*bubble_finite) == a1/6)
    check("mixed_bulk_source_pole_contact_cancels_positive_epsilon_residue",
          sp.expand(finite_bare+finite_contact-a0*bubble_finite) == 0)
    check("normalization_only_at_epsilon_zero_suffices",
          sp.expand(finite_bare+finite_contact).subs(a0, 0) == 0)
    direct_rows = []
    for dotted in (0, 1):
        pair_numerator = (sp.I*sp.eye(4)[2+dotted, :]*slash(v)*slash(H(v))).applyfunc(sp.expand)
        numerator = eom_row.T*pair_numerator
        check(f"external_varied_f_cograph_is_not_zero_dot{dotted}", any(sp.expand(value) != 0 for value in numerator))
        zero(f"positive_epsilon_contact_all_original_entries_dot{dotted}",
             numerator*(finite_bare+finite_contact-a0*bubble_finite))
        direct_rows.append({"source_dotted_index": dotted,
                            "varied_f_first_ordered_output_numerator": sparse(numerator),
                            "complete_external_antisymmetry": "subtract its transpose with (C,p) exchanged with (D,v)",
                            "colour_before_external_exchange": "delta_AC F_BED + delta_BC F_AED; finite invariant quadratic colour coefficients may replace the deltas",
                            "pole_scalar": "1/(6*epsilon)",
                            "renormalized_bubble_scalar": "5/18-log(v^2/mu^2)/6"})

    for valence in (2, 3, 4):
        check(f"local_two_loop_bulk_coupling_exclusion_valence{valence}", 4+valence-2 > 3)
    check("two_one_loop_bulk_terms_exceed_g3", 2+2 > 3)

    return {
        "scope": "Leading g^3, selected rigid ghost, antifield-degree-zero ff barlambda -> Lambda Lambda: finite one-loop bulk/restoring gate. This does not replace full ordinary source/partner matching.",
        "source": "original completed f^A f^B barlambda_dot_a^E, both dotted indices",
        "output": "ordered full original Lambda^C(p), Lambda^D(v), all16 entries per dotted index",
        "source_census": census_rows,
        "open_clifford_records": open_records,
        "finite_ordinary_basis": [
            "barred Majorana kinetic; independent hatted kinetic and hatted axial kinetic",
            "all seven symmetric split-vector degree2 tensors, plus an auxiliary-mass metric if infrared rearrangement is used",
            "barred/hatted ghost kinetic; auxiliary D^2; same fixed Feynman gauge",
            "LLV vector and optional axial tensors, vector cubic, ghost-vector cubic; quartic finite terms begin above g^3",
        ],
        "finite_antifield_basis_relevant_to_source": [
            "V^ddagger QV: barred coefficient rV acts on each field-strength factor; hatted V does not occur in the original source",
            "Lambda^ddagger QLambda: barred-curvature and auxiliary pieces have wrong chirality for barlambda; mixed/hat-curvature constant-spinor bilinears vanish by rank1/rank2 transpose",
            "D^ddagger QD: no paired D in the source",
            "ordinary gauge-BRST antifields: derivative-of-ghost term is transverse, remaining cVVbarlambda has no1PI graph with rigid mixing",
            "nonminimal rigid-ghost mixing has the wrong rigid-ghost degree when acting on the completed f antifield; terms with two antifields leave at least one antifield",
        ],
        "arbitrary_laurent_zero_scope": "ordinary E-action insertions, Delta0 finite-action insertions, and full Delta_ct double insertions vanish for arbitrary Laurent coefficients. Internal-varied-f direct source cographs also vanish before Laurent expansion.",
        "nonzero_direct_finite_topology": direct_rows,
        "finite_normalization": "Only b_fin(0)=rV_fin(0)=0 is imposed. The surviving bare finite cograph and (S_fin^(1),deltaO^(1)) pole contact must be combined at full epsilon before taking their limit.",
        "completed_source_input": "The complete ordinary g1 source pole is the sum of each completed spectator f times the full open f*barlambda pair pole; its independent antifield/ghost completion is supplied by the mixed source-matching packet.",
        "not_claimed": [
            "No direct ordinary pole source cograph is assigned zero: its coefficients may contain1/epsilon and require the separate full QAP/K source matching.",
            "No finite independent composite-source or classical-partner change is fixed here.",
            "No numerical physical Q2 coefficient is inferred without the complete graph sum and source matching.",
            "Other input words, derivative sources, higher powers of g and antifield outputs are not covered.",
        ],
        "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    options = parser.parse_args()
    data = certificate()
    text = json.dumps(data, indent=2, sort_keys=True)+"\n"
    path = Path(__file__).with_suffix(".json")
    if options.check:
        assert path.read_text() == text, "mixed bulk counterterm certificate changed"
    else:
        path.write_text(text)
    print(json.dumps({"check_count": data["check_count"], "all_checks_pass": data["all_checks_pass"]}))


if __name__ == "__main__":
    main()
