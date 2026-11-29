#!/usr/bin/env python3
"""Full-denominator Schwinger numerator of original open breaking graphs.

This is a new calculation.  No finite Taylor moment or Ward prediction
is used to assign a massless integral.  The evaluated tensor coefficient
has barred external momenta; the ledger also records the full continued
mean momenta needed for the unrestricted Gaussian representation.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
from itertools import product
import json
import math
from pathlib import Path
import sys
import time

import sympy as sp
from sympy.polys.domains import QQ_I

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import q2_open_breaking_tensor as ORIGINAL
from q2_open_breaking_checks import canonical_colour, tuples

ALPHA = sp.symbols("x0:5")
EPSILON = sp.Symbol("epsilon")
P2, R2, PR = sp.symbols("p2 r2 p_dot_r")


def polynomial(expression):
    return sp.Poly(expression, *ALPHA, domain=QQ_I)


ZERO = polynomial(0)
ONE = polynomial(1)


def original_canonical_routing(terms, lines, assignment):
    """Relabel integration variables; never change an original line sign."""
    output_vertices = {output: slot[0] for slot, output in assignment.items()}
    assert set(output_vertices) == {0, 1}
    assert output_vertices[0] != output_vertices[1]
    source = 0
    inner = next(vertex for vertex in range(1, 4)
                 if vertex not in output_vertices.values())
    neighbours = defaultdict(list)
    for index, (first, second) in enumerate(lines):
        neighbours[first[0]].append((second[0], index))
        neighbours[second[0]].append((first[0], index))
    assert len(neighbours[source]) == len(neighbours[inner]) == 3
    assert all(len(neighbours[vertex]) == 2 for vertex in output_vertices.values())
    parallel = [index for neighbour, index in neighbours[source] if neighbour == inner]
    directed = {}
    if len(parallel) == 1:
        family = "122"
        wanted = [(source, inner, (-1, -1, 0, 0)),
                  (source, output_vertices[0], (1, 0, 1, 0)),
                  (output_vertices[0], inner, (1, 0, 0, 0)),
                  (source, output_vertices[1], (0, 1, 0, 1)),
                  (output_vertices[1], inner, (0, 1, 0, 0))]
        for parameter, (start, end, momentum) in enumerate(wanted):
            index = next(index for neighbour, index in neighbours[start] if neighbour == end)
            directed[index] = (parameter, start, end, momentum)
        far_output = None
    else:
        assert len(parallel) == 2
        family = "113"
        for parameter, index in enumerate(sorted(parallel)):
            directed[index] = (parameter, source, inner,
                               (1, 0, 0, 0) if parameter == 0 else (-1, -1, 0, 0))
        near, first_edge = next((vertex, index) for vertex, index in neighbours[source] if vertex != inner)
        far, second_edge = next((vertex, index) for vertex, index in neighbours[near] if vertex != source)
        last_edge = next(index for vertex, index in neighbours[far] if vertex == inner)
        far_output = next(output for output, vertex in output_vertices.items() if vertex == far)
        far_momentum = (1, 0) if far_output == 0 else (0, 1)
        directed[first_edge] = (2, source, near, (0, 1, 1, 1))
        directed[second_edge] = (3, near, far, (0, 1, *far_momentum))
        directed[last_edge] = (4, far, inner, (0, 1, 0, 0))
    assert len(directed) == len(lines) == 5
    momenta, full, parameters = {}, {}, {}
    for index, (first, second) in enumerate(lines):
        parameter, start, end, momentum = directed[index]
        assert {first[0], second[0]} == {start, end}
        values = momentum if first[0] == start else tuple(-v for v in momentum)
        for slot, sign in ((first, 1), (second, -1)):
            k, ell, p, r = (sign*value for value in values)
            momenta[slot] = (k, ell, (p,)*4+(r,)*4)
            full[slot] = (k, ell, p, r)
        parameters[index] = parameter
    for slot, output in assignment.items():
        p, r = (1, 0) if output == 0 else (0, 1)
        momenta[slot] = (0, 0, (p,)*4+(r,)*4)
        full[slot] = (0, 0, p, r)
    for vertex in range(1, 4):
        total = tuple(sum(full[slot][i] for slot in full if slot[0] == vertex) for i in range(4))
        assert total == (0, 0, 0, 0), (vertex, total)
    source_sum = tuple(sum(full[slot][i] for slot in full if slot[0] == 0) for i in range(4))
    assert source_sum == (0, 0, 1, 1)
    return family, far_output, momenta, full, parameters


@lru_cache(None)
def quadratic_data(family, far_output):
    x0, x1, x2, x3, x4 = ALPHA
    if family == "122":
        aa, bb, cc = x0+x1+x2, x0, x0+x3+x4
        jp, jr, kp, kr = x1, 0, 0, x3
        external = x1*P2+x3*R2
    else:
        aa, bb, cc = x0+x1, x1, x1+x2+x3+x4
        jp = jr = 0
        kp, kr = x2+(x3 if far_output == 0 else 0), x2+(x3 if far_output == 1 else 0)
        external = x2*(P2+R2+2*PR)+x3*(P2 if far_output == 0 else R2)
    determinant = sp.expand(aa*cc-bb*bb)
    full = sp.expand(determinant*external-cc*(jp*jp*P2+jr*jr*R2+2*jp*jr*PR)
                     -aa*(kp*kp*P2+kr*kr*R2+2*kp*kr*PR)
                     +2*bb*(jp*kp*P2+jr*kr*R2+(jp*kr+jr*kp)*PR))
    means = (polynomial(-cc*jp+bb*kp), polynomial(-cc*jr+bb*kr),
             polynomial(-aa*kp+bb*jp), polynomial(-aa*kr+bb*jr))
    covariances = (polynomial(cc/2), polynomial(-bb/2), polynomial(aa/2))
    return polynomial(determinant), full, means, covariances


class FullNumerator(ORIGINAL.OpenBreakingEngine):
    def numerator(self, *arguments, **keywords):
        # Retain all original branches in the continued representation;
        # target selection is made separately only for the evaluated
        # barred-momentum tensor coefficient.
        return super(ORIGINAL.OpenBreakingEngine, self).numerator(*arguments, **keywords)


@lru_cache(None)
def barred_gaussian(powers, family, far_output):
    _, _, means, covariances = quadratic_data(family, far_output)
    factors = [index for index, power in enumerate(powers) for _ in range(power)]
    assert len(factors) <= 2
    rows = []
    # Mean terms: each full-dimensional mean retains p and r separately.
    choices = []
    for index in factors:
        loop, component = divmod(index, 4)
        choices.append([(component, means[2*loop]), (4+component, means[2*loop+1])])
    for selected in product(*choices):
        coefficients, external = ONE, [0]*8
        for component, coefficient in selected:
            coefficients *= coefficient
            external[component] += 1
        if not coefficients.is_zero:
            rows.append((0, tuple(external), len(factors), coefficients))
    if len(factors) == 2:
        first, second = factors
        loop1, component1 = divmod(first, 4)
        loop2, component2 = divmod(second, 4)
        if component1 == component2:
            rows.append((1, (0,)*8, 0, covariances[loop1+loop2]))
    return tuple(rows)


def add(output, key, value):
    if not value.is_zero:
        output[key] = output.get(key, ZERO)+value


def run(dots=(0, 0, 1), limit=None, check=False):
    started = time.monotonic()
    data, externals, tasks, census = ORIGINAL.screened_graphs(dots)
    engine = FullNumerator(tuple(tuple(int(index == component) for index in range(4))
                                 for component in range(4))*2,
                           external_degree=4)
    accumulated, graph_records, checks = {}, [], {}
    counts = Counter()
    for number, (key, multiplicity, original_candidates) in enumerate(tasks[:limit]):
        family_name, multiset, source_index, indices, line_tuples, assignments = key
        lines, assignment = list(line_tuples), dict(assignments)
        terms = ORIGINAL.ORIGINAL.RUN.terms_for_key(data, key)
        denominator = math.prod(math.factorial(multiset.count(index)) for index in set(multiset))
        graph_weight = Fraction(data["family_signs"][family_name]*multiplicity, denominator)
        family, far_output, momenta, full_momenta, parameters = original_canonical_routing(terms, lines, assignment)
        determinant, second_polynomial, means, covariances = quadratic_data(family, far_output)
        engine.E.set_lines(len(lines))
        answer = engine.numerator(terms, lines, assignment, momenta, externals)
        assert answer is not None
        wick_colour_sign, colour, line_pairs, branches = answer
        canonical, colour_sign = canonical_colour(colour)
        assert colour_sign
        counts[family] += 1
        counts["full_original_propagator_branches"] += len(branches)
        retained = 0
        graph_terms = {}
        general_branches = []
        for numerator, structure in branches:
            general_branches.append({
                "hat_words": structure["words"],
                "original_hatted_path_ordering_sign": str(structure["sign"]),
                "original_empty_metric_cycles": [sorted(value) for value in structure["empty"]],
                "original_hatted_node_owners": [[node, owner] for node, owner in
                                                 sorted(structure["owner"].items(), key=lambda item: repr(item[0]))],
                "original_endpoint_roles": structure["endpoint_roles"],
                "original_paths": structure["original_open_paths"],
                "original_metric_edges": structure["label_edges"],
                "hatted_momentum_nodes": [
                    {"node": node, "original_owner": owner,
                     "full_momentum_coefficients_k_l_p_r": full_momenta[line_pairs[owner[1]][0]]}
                    for node, loop, owner in structure["K"]],
                "target_capable_at_barred_external_momenta": structure["target_capable"],
                "barred_numerator": [
                    {"loop_component_powers": powers, "external_component_powers": external,
                     "real": tensor.real.tolist(), "imaginary": tensor.imaginary.tolist(),
                     "denominator": tensor.denominator}
                    for (densities, powers, external, hats), tensor in numerator.t.items()]})
            if not structure["target_capable"]:
                continue
            retained += 1
            hat = engine.hat_pairs(structure, "G", lambda a, b: (a, b), None, None)
            for (densities, powers, external, unused_hats), tensor in numerator.t.items():
                assert not any(densities) and not any(unused_hats)
                assert sum(powers)+sum(external) <= 2
                for hat_powers, dimensional in hat.items():
                    hat_pairs = sum(hat_powers)
                    assert hat_pairs in (1, 2)
                    hat_numerator = ONE
                    for covariance, power in zip(covariances, hat_powers):
                        hat_numerator *= covariance**power
                    for bar_pairs, extra_external, number_means, bar_numerator in barred_gaussian(tuple(powers), family, far_output):
                        gaussian_pairs = hat_pairs+bar_pairs
                        assert gaussian_pairs in (1, 2)
                        external_powers = tuple(a+b for a, b in zip(external, extra_external))
                        assert sum(external_powers) == 4-2*gaussian_pairs
                        residual_determinant = 4-2*gaussian_pairs-number_means
                        assert residual_determinant >= 0
                        alpha_numerator = (hat_numerator*bar_numerator
                                           *determinant**residual_determinant)
                        assert alpha_numerator.total_degree() == (5 if gaussian_pairs == 1 else 2)
                        for (internal, outer), coefficient in dimensional.items():
                            assert internal == 0
                            common = graph_weight*wick_colour_sign*colour_sign*coefficient*(-2)**outer
                            for row, column in product(range(4), repeat=2):
                                value = (sp.Integer(int(tensor.real[row, column]))
                                         +sp.I*int(tensor.imaginary[row, column]))/tensor.denominator
                                if not value:
                                    continue
                                target = (family, far_output, gaussian_pairs, outer, canonical,
                                          external_powers, row, column)
                                add(graph_terms, target, alpha_numerator*(sp.Rational(common.numerator, common.denominator)*value))
        counts["retained_barred_target_branches"] += retained
        if family == "113":
            assert all(value.is_zero for value in graph_terms.values())
            counts["length_113_graphs_zero_before_parameter_integration"] += 1
        for target, value in graph_terms.items():
            add(accumulated, target, value)
        graph_record = {
            "original_graph_key": key, "original_multiplicity": multiplicity,
            "original_weight_before_Wick_colour": str(graph_weight),
            "literal_Wick_colour_sign": wick_colour_sign,
            "unreduced_original_colour": colour, "canonical_colour": canonical,
            "canonical_colour_sign": colour_sign, "denominator_topology": family,
            "far_output_on_length_three_path": far_output,
            "line_to_Schwinger_parameter": parameters,
            "full_original_momentum_routing": [
                {"slot": slot, "coefficients_k_l_p_r": values}
                for slot, values in sorted(full_momenta.items())],
            "first_Symanzik_polynomial": str(determinant.as_expr()),
            "second_Symanzik_polynomial_full_scalar_products": str(second_polynomial),
            "nonzero_barred_target_parameter_polynomials": sum(not value.is_zero for value in graph_terms.values()),
            "computed_full_continued_numerator_sha256": hashlib.sha256(
                json.dumps(general_branches, sort_keys=True, separators=(",", ":")).encode()).hexdigest()}
        if dots == (0, 0, 1):
            graph_record["full_continued_numerator_branches"] = general_branches
        graph_records.append(graph_record)
        if (number+1) % 10 == 0 or number+1 == len(tasks) or limit is not None:
            print(json.dumps({"graph": number+1, "of": len(tasks), "topology": family,
                          "full_branches": len(branches), "retained_branches": retained,
                          "nonzero_graph_polynomials": sum(not v.is_zero for v in graph_terms.values()),
                              "elapsed_seconds": round(time.monotonic()-started, 2)}), flush=True)
    accumulated = {key: value for key, value in accumulated.items() if not value.is_zero}
    if limit is None:
        checks["all_original_target_graphs_102"] = len(graph_records) == 102
        checks["all_original_target_branches_168"] = counts["retained_barred_target_branches"] == 168
        checks["theta_path_122_graphs_60"] = counts["122"] == 60
        checks["theta_path_113_graphs_42"] = counts["113"] == 42
        assert all(checks.values()), checks
    report = {
        "schema": "stage30-original-open-massless-breaking-Schwinger-v1",
        "source_dots": dots, "complete_graph_set": limit is None,
        "scope": "Direct full-denominator Schwinger numerator of the original102 graphs. The complete continued numerator branches and full external-hat mean momenta are retained in the representation. The summed rank-three/open-two/open-one coefficient uses barred external momenta. No massless finite coefficient has yet been assigned by this file.",
        "measure": "exp(2 gammaE epsilon) mu^(4epsilon)/(16pi^2)^2 integral_{x_i>=0,sum x_i=1} dx0...dx4",
        "common_kernel": "Gamma(2epsilon) U^(-5+3epsilon) F^(-2epsilon)",
        "one_pair_polynomial_multiplier": "1",
        "two_pair_polynomial_multiplier": "F/(2epsilon-1)",
        "dimensional_power": "epsilon^power; (-2)^power is already included in polynomial",
        "general_full_continued_Gaussian": "For the four original propagator momentum factors: product of four full mean vectors, plus the six one-pair contractions times the remaining two full means, plus the three two-pair contractions. The full mean of edge_i is (U*c_ip+k_i*mean_k_p+l_i*mean_l_p)/U times p plus the corresponding r coefficient; covariance is (C*k_i*k_j-B*(k_i*l_j+l_i*k_j)+A*l_i*l_j)/(2U) times the full metric. The Schwinger scale integration for j pairs is Gamma(1+2epsilon-j) U^(-2+epsilon)(F/U)^(-1-2epsilon+j). No hatted external mean is dropped in this representation.",
        "original_graph_records": graph_records,
        "counts": dict(counts), "checks": checks,
        "summed_open_tensor_polynomials": [
            {"topology": key[0], "far_output": key[1], "Gaussian_pairs": key[2],
             "epsilon_power": key[3], "canonical_colour": key[4],
             "external_component_powers": key[5], "output_row": key[6], "output_column": key[7],
             "exact_parameter_polynomial": str(value.as_expr())}
            for key, value in sorted(accumulated.items(), key=lambda item: repr(item[0]))]}
    suffix = "_"+"".join(map(str, dots))+("_limited" if limit is not None else "")
    path = HERE/("q2_open_massless_breaking"+suffix+".json.gz")
    encoded = (json.dumps(report, sort_keys=True, indent=2)+"\n").encode()
    if check:
        assert gzip.decompress(path.read_bytes()) == encoded, "massless original numerator changed"
    else:
        path.write_bytes(gzip.compress(encoded, mtime=0))
    print(json.dumps({"output": str(path), "counts": dict(counts),
                      "summed_polynomials": len(accumulated),
                      "elapsed_seconds": round(time.monotonic()-started, 2)}), flush=True)
    return report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dots", default="001")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    run(tuple(map(int, args.dots)), args.limit, args.check)


if __name__ == "__main__":
    main()
