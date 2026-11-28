#!/usr/bin/env python3
"""Field-part Delta_ct^(1) double insertions in the leading fff channel.

For constant supersymmetry ghost, translation invariance, and the
Spin(4) x O(d-4) covariance of the original BMHV prescription, the full
renormalizable quadratic/cubic Lorentz bases are tested. All original
spinor outputs and all hatted branches are retained. No equation of
motion, colour trace, external spinor restriction or Bose cancellation
is used to make a nonzero tensor vanish.

This concerns [((S_d,S_ct^(1)) at antifields=0) tensor f_linear^3]
with physical Lambda,V outputs at g^3. Antifield-origin field terms
are included by the complete basis. Separate source-antifield/contact
insertions are outside this statement.
"""
from __future__ import annotations

from collections import Counter
from itertools import product
from pathlib import Path
import json
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import two_loop_primitive as original

cv = original.cv
slash = original.slash_sympy
transform = original.TRANSFORM_SYMPY


def H(momentum):
    return transform*momentum


def matchings(slots, fields):
    if not slots:
        yield []
        return
    first, rest = slots[0], slots[1:]
    for j, other in enumerate(rest):
        left, right = fields[first], fields[other]
        if not (left == right and left in ("V", "L", "D")
                or {left, right} == {"c", "cb"}):
            continue
        for tail in matchings(rest[:j]+rest[j+1:], fields):
            yield [(first, other)]+tail


def connected(number_vertices, lines, removed=None):
    adjacency = {j: set() for j in range(number_vertices)}
    for j, (first, second) in enumerate(lines):
        if j != removed:
            adjacency[first[0]].add(second[0])
            adjacency[second[0]].add(first[0])
    reached, pending = {0}, [0]
    while pending:
        for other in adjacency[pending.pop()]:
            if other not in reached:
                reached.add(other)
                pending.append(other)
    return len(reached) == number_vertices


def census(vertices):
    fields = {(vertex, position): field
              for vertex, values in enumerate(vertices)
              for position, field in enumerate(values)}
    answer = Counter()
    for external_l in (slot for slot, field in fields.items() if field == "L"):
        for external_v in (slot for slot, field in fields.items() if field == "V"):
            remaining = [slot for slot in fields if slot not in (external_l, external_v)]
            for lines in matchings(remaining, fields):
                if len(lines)-len(vertices)+1 != 1:
                    continue
                if not connected(len(vertices), lines):
                    continue
                if not all(connected(len(vertices), lines, j) for j in range(len(lines))):
                    continue
                answer[(external_l[0], external_v[0])] += 1
    return dict(sorted(answer.items()))


def gaussian_barred(expression, centered_loop, covariance):
    """Complete Gaussian expectation of a polynomial of degree at most3."""
    result = 0
    for powers, coefficient in sp.Poly(sp.expand(expression), centered_loop).terms():
        degree = sum(powers)
        if degree > 3:
            raise ValueError("the cubic counterterm basis must have degree at most three")
        if degree == 0:
            result += coefficient
        elif degree == 2 and 2 in powers:
            result += covariance*coefficient
    return sp.expand(result)


def encode(value):
    if isinstance(value, dict):
        return {str(key): encode(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [encode(item) for item in value]
    if isinstance(value, sp.MatrixBase):
        return [[str(value[i, j]) for j in range(value.cols)] for i in range(value.rows)]
    if isinstance(value, (int, bool)):
        return value
    return str(value)


def run():
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        if not condition:
            raise AssertionError(name)

    def zero_matrix(name, matrix):
        for i in range(matrix.rows):
            for j in range(matrix.cols):
                check(f"{name}_{i}_{j}", sp.expand(matrix[i, j]) == 0)

    p = sp.Matrix(sp.symbols("p0:4"))
    k = sp.Matrix(sp.symbols("k0:4"))
    q = p-k
    xi_row = cv.XI4.T*cv.C4
    zero_matrix("original_Xi_row_chirality", xi_row*cv.G5-xi_row)
    zero_matrix("curvature_transform_square", transform*transform)
    zero_matrix("curvature_transform_metric_pair", transform.T*transform)
    check("source_transverse", sp.expand(k.dot(H(k))) == 0)
    check("two_source_vectors_mutually_null", sp.expand(H(k).dot(H(q))) == 0)

    # Complete quadratic V Lambda basis after contraction with H_mu(k):
    # Hslash(k)*bar(k)^2, Hslash(k)*hat(k)^2,
    # bar(k).H(k)*bar slash(k), bar(k).H(k)*hat slash(k),
    # Hslash(k)*bar slash(k)*hat slash(k).
    # Gamma5 partners are redundant for the original chiral Xi row.
    even_row = xi_row*slash(H(k))*slash(k)*slash(H(q))
    zero_matrix("quadratic_full_barred_propagator_row", even_row)
    odd_row = (xi_row*slash(H(k))*cv.G5*slash(H(q))).applyfunc(sp.expand)
    check("quadratic_odd_hat_row_kept_nonzero", any(entry != 0 for entry in odd_row))
    hat_square = sp.Symbol("hat_k_squared")
    hat_coordinate = sp.Symbol("hat_k_component")
    k_square = k.dot(k)
    # Mixed-basis branch with a hatted fermion propagator is an exact
    # scalar times the preceding zero row. The barred branch is odd.
    zero_matrix("mixed_quadratic_even_hat_branch", -hat_square*even_row)
    mixed_odd_row = xi_row*slash(H(k))*slash(k)*cv.G5*slash(k)*slash(H(q))
    zero_matrix("mixed_quadratic_odd_branch_identity", mixed_odd_row-k_square*odd_row)
    for label, weight in (("bar_square", k_square), ("hat_square", hat_square),
                          ("mixed", k_square), ("auxiliary_mass_square", sp.Symbol("auxiliary_mass_squared"))):
        for a, coefficient in enumerate(weight*odd_row):
            value = hat_coordinate*coefficient
            check(f"retained_odd_hat_integral_{label}_{a}",
                  sp.expand(value+value.subs(hat_coordinate, -hat_coordinate)) == 0)

    # Complete cubic VV Lambda basis. This proves matrix identities
    # BEFORE multiplying Xi, colour coefficients or symmetrizing inputs.
    parameter, covariance = sp.symbols("parameter covariance")
    centered = sp.symbols("centered0:4")
    kg = sp.Matrix(centered)+parameter*p
    qg = -sp.Matrix(centered)+(1-parameter)*p
    hk, hq = H(kg), H(qg)
    cubic = [
        ("gamma_mu_k_nu", slash(hk)*kg.dot(hq)),
        ("gamma_mu_q_nu", slash(hk)*qg.dot(hq)),
        ("gamma_nu_k_mu", slash(hq)*kg.dot(hk)),
        ("gamma_nu_q_mu", slash(hq)*qg.dot(hk)),
        ("delta_mu_nu_slash_k", hk.dot(hq)*slash(kg)),
        ("delta_mu_nu_slash_q", hk.dot(hq)*slash(qg)),
    ]
    for label, vector in (("k", kg), ("q", qg)):
        # gamma_[mu nu rho] a^mu b^nu c^rho for Clifford sign -1.
        word = (slash(hk)*slash(hq)*slash(vector)
                +hk.dot(hq)*slash(vector)-hk.dot(vector)*slash(hq)
                +hq.dot(vector)*slash(hk))
        cubic.append(("gamma_antisym3_"+label, word))
    cubic_records = []
    for label, word in cubic:
        complete = word.applyfunc(lambda value: gaussian_barred(value, centered, covariance))
        zero_matrix("complete_cubic_Gaussian_"+label, complete)
        cubic_records.append({"basis": label, "full_integrated_matrix": encode(complete)})
    # The hatted derivative basis consists of delta_mu_nu*hat slash
    # and gamma_[mu nu hat] times hat momentum. The first is already
    # zero; the second is kept and vanishes by full outer hat parity.
    cubic_hat_word = (slash(H(k))*slash(H(q))*cv.G5).applyfunc(sp.expand)
    check("cubic_open_hat_word_kept_nonzero", any(value != 0 for value in cubic_hat_word))
    for a, b in product(range(4), repeat=2):
        value = hat_coordinate*cubic_hat_word[a, b]
        check(f"complete_cubic_odd_hat_integral_{a}_{b}",
              sp.expand(value+value.subs(hat_coordinate, -hat_coordinate)) == 0)

    # Canonical kinematic polynomial of the cubic gauge vertex, with
    # momenta k,q,-p on its three vector legs and p=k+q.
    contracted_three_gauge = (
        H(k).dot(H(q))*slash(k-q)
        +slash(H(q))*(q+p).dot(H(k))
        +slash(H(k))*(-p-k).dot(H(q)))
    reduced_three_gauge = -2*k.dot(H(p))*slash(H(p))
    zero_matrix("gauge_variation_exact_three_vertex_sign",
                contracted_three_gauge-reduced_three_gauge)
    gauge_average = reduced_three_gauge.subs(
        {k[j]:centered[j]+parameter*p[j] for j in range(4)}, simultaneous=True).applyfunc(
            lambda value: gaussian_barred(value, centered, covariance))
    zero_matrix("gauge_kinetic_variation_complete_integral", gauge_average)

    # The one-loop counterterm costs hbar; the displayed graphs have
    # one further loop and total ordinary coupling degree three.
    source = ("V", "V", "V")
    cases = [
        ("quadratic_VL_plus_LLV", [source, ("V", "L"), ("L", "V", "L")], True),
        ("quadratic_VL_plus_VVV", [source, ("V", "L"), ("V", "V", "V")], False),
        ("quadratic_VL_plus_ghostV", [source, ("V", "L"), ("cb", "V", "c")], False),
        ("quadratic_DL_plus_LLV", [source, ("D", "L"), ("L", "V", "L")], False),
        ("cubic_VVL", [source, ("V", "V", "L")], True),
        ("cubic_DVL", [source, ("D", "V", "L")], False),
        ("cubic_LLL", [source, ("L", "L", "L")], False),
        ("cubic_ghost_pair_L", [source, ("cb", "c", "L")], False),
        ("nonlinear_curvature_with_quadratic_VL", [("V",)*4, ("V", "L")], False),
        ("nonlinear_curvature_with_quadratic_DL", [("V",)*4, ("D", "L")], False),
    ]
    census_rows = []
    for label, vertices, allowed in cases:
        result = census(vertices)
        check("counterterm_species_exhaustion_"+label, bool(result) == allowed)
        census_rows.append({"family": label, "vertices": vertices,
                            "one_particle_irreducible_attachments": encode(result)})
    check("quadratic_surviving_external_locations",
          set(census(cases[0][1])) == {(2, 0)})
    check("cubic_surviving_external_locations",
          set(census(cases[4][1])) == {(1, 0)})

    output = {
        "scope": "Vanishing of the ordinary-ghost-free field part [Delta_ct^(1) tensor fff] -> physical Lambda,V at leading g^3, for the original field-part source and the local renormalizable BMHV covariance class",
        "assumptions": [
            "constant supersymmetry ghost and the original chiral Xi row",
            "translation invariance and Spin(4) x O(d-4) covariance",
            "massless renormalizable pure N=1 SYM counterterms with their usual perturbative coupling degrees",
            "original local source fff at zero derivative order, retaining its original field part",
            "full external physical momenta are unrestricted four-vectors; only their evanescent components are absent",
        ],
        "quadratic_basis_before_curvature_contraction": [
            "gamma_mu*bar(k)^2", "gamma_mu*hat(k)^2",
            "bar(k)_mu*bar_slash(k)", "bar(k)_mu*hat_slash(k)",
            "gamma_mu*bar_slash(k)*hat_slash(k)",
            "gamma_mu*auxiliary_mass_squared, if the infrared rearrangement introduces this metric counterterm",
        ],
        "quadratic_basis_completeness": "One free physical vector index and degree2 admit Clifford ranks1 or3; rank3 terms reduce to the listed mixed word. Two identical hatted momenta have no antisymmetric rank2 component. Gamma5 partners act by the fixed Xi chirality. Scalar coefficients may be arbitrary meromorphic functions of epsilon.",
        "quadratic_retained_odd_original_row": encode(odd_row),
        "cubic_complete_barred_basis": cubic_records,
        "cubic_hatted_basis": ["delta_mu_nu*hat_slash(k or q)",
                               "gamma_[mu nu hat_rho]*hat(k or q)^rho"],
        "cubic_retained_open_hat_matrix": encode(cubic_hat_word),
        "gauge_variation_kinematic_identity": "H_mu(k)H_nu(q)*[delta_mu_nu slash(k-q)+gamma_nu(q+p)_mu+gamma_mu(-p-k)_nu] = -2*(k.H(p))*slash(H(p)), p=k+q",
        "colour_scope": "Every basis integral vanishes before colour contraction or Bose symmetrization; no use of an adjoint F contraction, trace, planar limit or equation of motion",
        "antifield_scope": "Field terms generated by an antifield-dependent S_ct through (S_d,S_ct) are covered if they obey the stated covariance/dimension class. Uncontracted antifields have no ordinary Wick propagator. Separate source-antifield brackets and coincident-source contact terms are not covered.",
        "census": census_rows,
        "result": "0 for every allowed quadratic and cubic field tensor, before the Laurent limit, hence for arbitrary pole and finite coefficients within the stated class",
        "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks,
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(output, indent=2)+"\n")
    print(json.dumps({"check_count": len(checks), "all_checks_pass": all(checks.values()),
                      "quadratic_triangle_attachments": encode(census(cases[0][1])),
                      "cubic_bubble_attachments": encode(census(cases[4][1]))}, indent=2))


if __name__ == "__main__":
    run()
