#!/usr/bin/env python3
"""Independent derivative-source forest audit for the serial self-energy family.

The original undifferentiated forest census cannot simply be reused:
source-containing subgraphs become superficially divergent at derivative
degree two.  They are retained here, and their actual cographs are shown
to be massless polynomial tadpoles.  A nonzero local ultraviolet tensor
is calculated to rule out a spurious holomorphic-numerator zero.
"""
from __future__ import annotations

import argparse
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage25"))
import conventions as ORIGINAL


def original_graph(left, right):
    edges, bubbles = [], []
    for side, count, endpoint in (("left", left, "C"),
                                  ("right", right, "D")):
        previous = "source"
        for number in range(count):
            first, second = f"{side}{number}in", f"{side}{number}out"
            edges.append((previous, first, "fermion"))
            bubbles.append((len(edges), len(edges) + 1))
            edges.extend(((first, second, "fermion"),
                          (first, second, "vector")))
            previous = second
        edges.append((previous, endpoint, "fermion"))
    edges.append(("C", "D", "vector"))
    return edges, bubbles


def connected(edges, vertices):
    if not vertices:
        return False
    reached = {next(iter(vertices))}
    while True:
        updated = reached | {vertex for first, second, _ in edges
                             if first in reached or second in reached
                             for vertex in (first, second)}
        if updated == reached:
            return reached == vertices
        reached = updated


def exhaustive_source_cycles(left, right):
    edges, bubbles = original_graph(left, right)
    all_vertices = {vertex for edge in edges for vertex in edge[:2]}
    rows = []
    for mask in range(1, (1 << len(edges)) - 1):
        labels = frozenset(index for index in range(len(edges))
                           if mask & (1 << index))
        selected = [edges[index] for index in labels]
        vertices = {vertex for edge in selected for vertex in edge[:2]}
        loops = len(selected) - len(vertices) + 1
        if "source" not in vertices or loops < 1:
            continue
        if not connected(selected, vertices):
            continue
        if any(not connected(selected[:index] + selected[index + 1:], vertices)
               for index in range(len(selected))):
            continue
        missing = [index for index in range(len(edges)) if index not in labels]
        vectors = sum(edges[index][2] == "vector" for index in missing)
        fermions = len(missing) - vectors
        assert vertices == all_vertices
        assert all(len(labels & set(bubble)) in (1, 2) for bubble in bubbles)
        assert set(missing) <= {index for bubble in bubbles for index in bubble}
        assert loops == left + right + 1 - vectors - fermions
        degree = 4 * loops - sum(1 if kind == "fermion" else 2
                                for _, _, kind in selected)
        assert degree == -2 * vectors - 3 * fermions
        rows.append({"edges": sorted(labels), "loops": loops,
                     "degree_before_source_derivatives": degree,
                     "missing_vector_edges": vectors,
                     "missing_fermion_edges": fermions,
                     "all_original_vertices_retained": True,
                     "contracted_cograph_edges": [
                         {"original_edge": index,
                          "species": edges[index][2],
                          "endpoints_after_contraction": ["source_counterterm",
                                                          "source_counterterm"]}
                         for index in missing]})
    expected = set()
    for choices in product(("both", "fermion", "vector"), repeat=len(bubbles)):
        if all(choice == "both" for choice in choices):
            continue
        labels = set(range(len(edges)))
        for (fermion, vector), choice in zip(bubbles, choices):
            if choice == "fermion":
                labels.remove(vector)
            elif choice == "vector":
                labels.remove(fermion)
        expected.add(tuple(sorted(labels)))
    assert {tuple(row["edges"]) for row in rows} == expected
    assert len(rows) == 3 ** len(bubbles) - 1
    degree_counts = Counter(row["degree_before_source_derivatives"] for row in rows)
    formula_counts = Counter()
    for vectors in range(len(bubbles) + 1):
        for fermions in range(len(bubbles) + 1 - vectors):
            if vectors == fermions == 0:
                continue
            multiplicity = (sp.factorial(len(bubbles))
                            / sp.factorial(vectors) / sp.factorial(fermions)
                            / sp.factorial(len(bubbles) - vectors - fermions))
            formula_counts[-2 * vectors - 3 * fermions] += int(multiplicity)
    assert degree_counts == formula_counts
    return {"placement": [left, right], "original_edges": edges,
            "all_proper_source_cycles": rows,
            "degree_multiplicities": {str(key): value
                                      for key, value in sorted(degree_counts.items())}}


def forests_at_degree(census, derivative_degree):
    left, right = census["placement"]
    edges, bubbles = original_graph(left, right)
    candidates = [{"edges": frozenset(pair), "source": False}
                  for pair in bubbles]
    candidates += [{"edges": frozenset(row["edges"]), "source": True}
                   for row in census["all_proper_source_cycles"]
                   if row["degree_before_source_derivatives"] + derivative_degree >= 0]
    for row in candidates:
        row["vertices"] = {vertex for index in row["edges"]
                           for vertex in edges[index][:2]}
    counts = Counter()
    for mask in range(1 << len(candidates)):
        selected = [row for index, row in enumerate(candidates) if mask & (1 << index)]
        if any(not (first["edges"] <= second["edges"]
                    or second["edges"] <= first["edges"]
                    or first["vertices"].isdisjoint(second["vertices"]))
               for first, second in combinations(selected, 2)):
            continue
        source_members = [row for row in selected if row["source"]]
        if not source_members:
            counts["nonzero_possible_bulk_only_forests"] += 1
            continue
        maximal = max(source_members, key=lambda row: len(row["edges"]))
        assert all(row["edges"] <= maximal["edges"] for row in source_members)
        missing = set(range(len(edges))) - maximal["edges"]
        assert missing
        assert all(set(edges[index][:2]) <= maximal["vertices"] for index in missing)
        counts["source_forests_with_polynomial_massless_tadpole_cographs"] += 1
    assert counts["nonzero_possible_bulk_only_forests"] == 2 ** (left + right)
    return {"source_derivative_degree": derivative_degree,
            "proper_source_candidates": sum(row["source"] for row in candidates),
            **dict(counts)}


def rank_six_original_tensor():
    """Compute a barred-basis coefficient, with all four output columns open.

    This is a nonzero coefficient of the full continued open Clifford tensor,
    not a replacement for its independent hatted tensors. No terminal output
    spinor state or equation of motion is inserted.
    """
    momentum = sp.symbols("k0:4")
    slash = sum((momentum[index] * ORIGINAL.GAMMA[index] for index in range(4)),
                sp.zeros(4))
    first_derivative = sum(ORIGINAL.SIG[index][0, 0] * momentum[index]
                           for index in range(4))
    second_derivative = sum(ORIGINAL.SIG[index][0, 1] * momentum[index]
                            for index in range(4))
    assert sp.expand(sum(ORIGINAL.SIG[index][0, 0]
                         * ORIGINAL.SIG[index][0, 1] for index in range(4))) == 0

    def gaussian_wick(polynomial):
        result = 0
        for powers, coefficient in sp.Poly(sp.expand(polynomial), *momentum).terms():
            assert sum(powers) == 6 or coefficient == 0
            if any(power % 2 for power in powers):
                continue
            result += coefficient * sp.prod(sp.factorial2(power - 1)
                                             for power in powers if power)
        return sp.expand(result)

    records = []
    for alpha, beta in product(range(4), repeat=2):
        polynomial = sp.zeros(4)
        for vector in range(4):
            first = (slash * ORIGINAL.GAMMA[alpha] * slash
                     * ORIGINAL.GAMMA[beta] * slash * ORIGINAL.GAMMA[vector])[2, :]
            second = (slash * ORIGINAL.GAMMA[vector])[3, :]
            polynomial += first.T * second
        value = polynomial.applyfunc(
            lambda expression: gaussian_wick(expression * first_derivative * second_derivative))
        records.append({"barred_external_vector_indices": [alpha, beta],
                        "complete_four_by_four_barred_basis_coefficient": [
                            [str(entry) for entry in row] for row in value.tolist()]})
        if (alpha, beta) == (0, 1):
            witness = value
        if (alpha, beta) == (1, 0):
            reversed_witness = value
    assert witness[2, 3] == -64 * sp.I
    assert witness[3, 2] == 64 * sp.I
    assert witness[:2, :] == sp.zeros(2, 4)
    assert witness[:, :2] == sp.zeros(4, 2)
    assert reversed_witness == sp.zeros(4)
    # A local counterterm coefficient in a genuine gauge representation:
    # external source colours A=B=1, fermion colours C=D=2, and the two
    # external vector colours E=H=0, with F_abc = epsilon_abc.
    colour = sum(sp.LeviCivita(1, u, 0) * sp.LeviCivita(u, v, 0)
                 * sp.LeviCivita(v, x, y) * sp.LeviCivita(w, x, y)
                 * sp.LeviCivita(w, 2, m) * sp.LeviCivita(1, 2, m)
                 for u, v, w, x, y, m in product(range(3), repeat=6))
    assert colour == -2
    return {"source_dotted_indices": ["+", "-"],
            "ordered_source_derivative_indices": ["+", "-"],
            "ordinary_derivatives_both_on_first_source_factor": True,
            "all_barred_external_vector_pairs": records,
            "nonzero_open_output_entry": {"vectors": [0, 1],
                                          "outputs": [2, 3], "value": "-64*I"},
            "nonzero_ordered_su2_colour_factor": str(colour),
            "null_pairing_negative_control": "sigma_(+dot+) dot sigma_(+dot-)=0, but the full rank-six Wick coefficient is -64*I; derivative factors pair with the four original fermion momenta",
            "scope": "Nonzero barred-basis coefficient of the original continued open tensor. Independent hatted Clifford tensors are retained in the analytic formula, and are not replaced by this coefficient."}


def proper_prepared_radial_poles():
    epsilon, mass_log = sp.symbols("epsilon log_m2_over_mu2")
    # Independently expand the original gauge self-energy through its
    # finite scalar term: e^(gamma_E e) (1-e) Gamma(e) Gamma(1-e)^2 /
    # Gamma(2-2e) = 1/e + 1 + positive epsilon degrees.
    inner = 1 / epsilon + 1
    harmonic_four = sum(sp.Rational(1, j) for j in range(1, 5))
    # Rank-six outer moment: Gamma(2e)/(8 Gamma(5+e)); the normalized
    # Gamma(1+ae) Euler terms give -H_4/2 as its finite coefficient.
    outer_unsubtracted = (1 / (2 * epsilon) - harmonic_four / 2) / 192
    unsubtracted = sp.expand(inner * outer_unsubtracted
                             * (1 - 2 * epsilon * mass_log))
    inner_counterterm = sp.expand(-1 / epsilon
                                  * (1 / epsilon - mass_log) / 192)
    total = sp.expand(unsubtracted + inner_counterterm)
    assert total.coeff(epsilon, -2) == -sp.Rational(1, 384)
    assert total.coeff(epsilon, -1) == -sp.Rational(13, 4608)
    assert not total.coeff(epsilon, -1).has(mass_log)
    assert (-64 * sp.I) * total.coeff(epsilon, -2) == sp.I / 6
    return {"normalization": "(16*pi^2)^(-2), original ordered coupling/colour tensor and rank-six angular numerator removed",
            "rank_six_one_loop_scalar_pole": "1/(192*epsilon)",
            "rank_six_two_loop_proper_prepared_scalar_poles": {
                "-2": "-1/384", "-1": "-13/4608"},
            "rank_six_nonzero_tensor_double_pole_before_colour": "I/6",
            "auxiliary_mass_log_cancels_from_poles": True,
            "simple_pole_scope": "The scalar coefficient before expanding the full continued open Clifford tensor; its epsilon-dependent decomposition also contributes to individual simple-pole tensor coefficients.",
            "finite_amplitude_evaluated_with_auxiliary_mass": False}


def independent_gamma_comparison():
    """Separate short-array Gamma expansion of three new complete blocks.

    The first-derivative metric/mixed and momentum Beta integrals are
    rederived from their respective mean powers h and h+2. The second-
    derivative double contraction tests the negative-integer Gamma shift.
    No integration function from the author calculation is imported.
    """
    massless_log = sp.Symbol("log_p2_over_mu2")

    def multiply(first, second):
        return [sp.expand(sum(first[j] * second[k-j] for j in range(k+1)))
                for k in range(4)]

    def forest(remaining, derivative_degree, covariance_count):
        numerator = [(0, 1), (1, -1), (1, -1)] * remaining
        denominator = [(2, -2)] * remaining
        numerator += [(1-covariance_count, remaining+1),
                      (covariance_count+1, -1),
                      (derivative_degree+2-covariance_count, -remaining-1)]
        denominator += [(2, remaining), (derivative_degree+3, -remaining-2)]
        power = -(2-remaining)
        rational = [sp.Integer(1), 0, 0, 0]
        slopes = []
        for sign, factors in ((1, numerator), (-1, denominator)):
            for integer, slope in factors:
                slopes.append((sign, slope))
                if integer >= 1:
                    elementary = [(j, slope, sign) for j in range(1, integer)]
                else:
                    elementary = [(j, slope, -sign) for j in range(integer, 1)]
                for constant, slope, exponent in elementary:
                    if constant == 0:
                        power += exponent
                        rational = [value * sp.Integer(slope)**exponent
                                    for value in rational]
                    else:
                        series = [sp.binomial(exponent, k)
                                  * sp.Integer(constant)**(exponent-k)
                                  * sp.Integer(slope)**k for k in range(4)]
                        rational = multiply(rational, series)
        assert sum(sign*slope for sign, slope in slopes) == remaining+1
        rational = multiply(rational,
                            [sp.binomial(remaining, k)*(-1)**k for k in range(4)])
        linear = -(remaining+1)*massless_log
        quadratic = sp.zeta(2)*sum(sign*slope**2 for sign, slope in slopes)/2
        cubic = -sp.zeta(3)*sum(sign*slope**3 for sign, slope in slopes)/3
        exponential = [1, linear, quadratic+linear**2/2,
                       cubic+linear*quadratic+linear**3/6]
        regular = multiply(rational, exponential)
        prefactor = sp.binomial(2, remaining)*(-1)**(2-remaining)
        prefactor /= sp.Integer(2)**covariance_count
        return {power+k: sp.expand(prefactor*value)
                for k, value in enumerate(regular) if power+k <= 0}

    data = json.loads((HERE / "q3_derivative_selfenergy.json").read_text())
    references = data["all_twelve_placements_by_derivative_order"]
    records = []
    for degree, covariance, name in ((1, 1, "bb_np"),
                                     (1, 0, "bb_momentum"),
                                     (2, 2, "bb_double")):
        total = {power: sp.Integer(0) for power in (-3, -2, -1, 0)}
        forests = []
        for remaining in range(3):
            values = forest(remaining, degree, covariance)
            forests.append({str(power): str(value) for power, value in values.items()})
            for power in total:
                total[power] += values.get(power, 0)
        expected = references[str(degree)]["GG__none"][name]["coefficients"]
        for power, value in total.items():
            total[power] = sp.expand(value)
            assert sp.expand(total[power]-sp.sympify(expected[str(power)])) == 0
        if degree == 1 and covariance == 1:
            assert total[-3] == sp.Rational(1, 36)
            assert total[-2] == sp.Rational(5, 216)
            assert total[-1] == -sp.Rational(17, 1296)
            assert sp.expand(total[0] - (-massless_log**3/36+5*massless_log**2/72
                              -37*massless_log/216+sp.zeta(3)/18-sp.Rational(49, 7776))) == 0
        records.append({"derivative_degree": degree, "tensor": name,
                        "independent_grouped_forests": forests,
                        "independent_poles_and_finite": {
                            str(power): str(value) for power, value in total.items()}})
    return {"independently_rederived_blocks": records,
            "Laurent_coefficients_compared": 12,
            "negative_integer_Gamma_shift_checked": True,
            "scope": "Pure-gauge first-derivative metric/mixed and momentum blocks, plus the second-derivative double-contraction block; complete poles and finite terms. The other matter/mixed numerical blocks are outside this independent Gamma replay."}


def certificate():
    census = [exhaustive_source_cycles(left, count - left)
              for count in range(4) for left in range(count + 1)]
    three_loop = [row for row in census if sum(row["placement"]) == 2]
    forests = [{"placement": row["placement"],
                "derivative_degree_records": [forests_at_degree(row, degree)
                                               for degree in range(7)]}
               for row in three_loop]
    for row in forests:
        values = row["derivative_degree_records"]
        assert values[0]["proper_source_candidates"] == 0
        assert values[1]["proper_source_candidates"] == 0
        assert values[2]["proper_source_candidates"] == 2
        assert values[2]["source_forests_with_polynomial_massless_tadpole_cographs"] == 4
    return {"schema": "stage31-independent-derivative-source-forest-review-v1",
            "all_checks_pass": True,
            "independent_exhaustive_graph_censuses": census,
            "three_loop_full_forest_censuses": forests,
            "all_loop_analytic_result": {
                "proper_source_cycles": "3^(n-1)-1",
                "loops_after_omissions": "n-v-f",
                "source_subgraph_superficial_degree": "h-2*v-3*f",
                "multiplicity": "(n-1)!/[v! f! (n-1-v-f)!]",
                "meaning": "v omitted vector edges and f omitted fermion edges, with v+f>=1 and v+f<=n-1; h ordinary holomorphic derivatives at the original bilinear source",
                "source_forest_cograph_integrals": "0: each maximal source counterterm leaves only polynomial-weighted massless tadpoles; no original external momentum can enter a denominator",
                "active_bulk_only_forests_per_placement": "2^(n-1)"},
            "nonzero_degree_two_counterterm_tensor": rank_six_original_tensor(),
            "independently_calculated_radial_poles": proper_prepared_radial_poles(),
            "independent_new_derivative_integrals": independent_gamma_comparison(),
            "scope": "All finite derivative orders in the specified massless serial one-loop-self-energy family, with the ordinary bilinear derivative numerator. Covariant-connection source vertices and other original graph families remain separate. This proves a forest statement and supplies a nonzero omitted-subgraph pole; it is not physical Q3."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    report = certificate()
    encoded = json.dumps(report, indent=2, sort_keys=True) + "\n"
    target = Path(__file__).with_suffix(".json")
    if args.check:
        assert target.read_text() == encoded, "derivative source-forest review changed"
    else:
        target.write_text(encoded)
    print(json.dumps({"all_checks_pass": True,
                      "independent_graph_censuses": len(report["independent_exhaustive_graph_censuses"]),
                      "three_loop_placements": 3,
                      "first_new_source_degree": 2,
                      "nonzero_open_rank_six_witness": "-64*I",
                      "all_added_source_forests": "massless polynomial tadpoles, zero"}))


if __name__ == "__main__":
    main()
