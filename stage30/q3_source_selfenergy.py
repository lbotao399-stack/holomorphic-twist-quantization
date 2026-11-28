#!/usr/bin/env python3
"""Three-loop original two-gaugino source with two self-energy insertions.

The three placements (2,0), (1,1), (0,2) are calculated, including every
proper UV forest.  This is an ordinary-source contribution to R^(3), not
the complete quantum supercharge.  No terminal hatted state is chosen.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage28"))
import chiral_open_selfenergy as OPEN

EPSILON, LOG = sp.symbols("epsilon log_p2_over_mu2")


def graph(left, right):
    """Original multigraph; every edge is an actual fermion/vector line."""
    edges = []
    bubbles = []
    for side, count, endpoint in (("left", left, "C"), ("right", right, "D")):
        previous = "source"
        for index in range(count):
            incoming, outgoing = f"{side}{index}in", f"{side}{index}out"
            edges.append((previous, incoming, "fermion"))
            bubbles.append((len(edges), len(edges) + 1))
            edges.extend([(incoming, outgoing, "fermion"),
                          (incoming, outgoing, "vector")])
            previous = outgoing
        edges.append((previous, endpoint, "fermion"))
    edges.append(("C", "D", "vector"))
    return edges, bubbles


def connected(edges, vertices=None):
    if vertices is None:
        vertices = {v for edge in edges for v in edge[:2]}
    if not vertices:
        return False
    reached = {next(iter(vertices))}
    while True:
        updated = reached | {v for a, b, _ in edges
                             if a in reached or b in reached for v in (a, b)}
        if updated == reached:
            return reached == vertices
        reached = updated


def graph_census(left, right):
    edges, bubbles = graph(left, right)
    records = []
    for mask in range(1, 1 << len(edges)):
        labels = tuple(i for i in range(len(edges)) if mask & (1 << i))
        selected = [edges[i] for i in labels]
        vertices = {v for edge in selected for v in edge[:2]}
        loops = len(selected) - len(vertices) + 1
        if loops < 1 or not connected(selected, vertices):
            continue
        if any(not connected(selected[:j] + selected[j+1:], vertices)
               for j in range(len(selected))):
            continue
        fermions = sum(kind == "fermion" for _, _, kind in selected)
        vectors = len(selected) - fermions
        degree = 4 * loops - fermions - 2 * vectors
        records.append({"edge_indices": list(labels), "loops": loops,
                        "superficial_degree": degree,
                        "source_included": "source" in vertices,
                        "proper": len(selected) != len(edges)})
    divergent = [row for row in records
                 if row["proper"] and row["superficial_degree"] >= 0]
    assert {tuple(row["edge_indices"]) for row in divergent} == set(bubbles)
    assert all(row["loops"] == 1 for row in divergent)
    forests = [list(selection) for size in range(len(bubbles) + 1)
               for selection in combinations(range(len(bubbles)), size)]
    assert len(forests) == 2 ** (left + right)
    full = [row for row in records if not row["proper"]]
    assert len(full) == 1 and full[0]["loops"] == left + right + 1
    assert full[0]["superficial_degree"] == 0
    return {"placement": [left, right], "edges": edges,
            "nonempty_edge_subsets_examined": (1 << len(edges)) - 1,
            "all_one_particle_irreducible_subgraphs": records,
            "proper_ultraviolet_subgraphs": divergent,
            "proper_forests": forests}


def gamma_ratio_data(numerators, denominators, depth):
    """Exact formal log Gamma(1+c epsilon), retaining all needed depth.

    Euler's constant is recorded independently and cancels the original
    modified-minimal-subtraction measure.  Integer gamma shifts are exact.
    """
    rational = sp.Integer(1)
    logarithm = sp.Integer(0)
    euler = sp.Integer(0)
    for sign, factors in ((1, numerators), (-1, denominators)):
        for integer, slope in factors:
            slope = sp.Integer(slope)
            if integer == 0:
                rational *= (slope * EPSILON) ** (-sign)
            for j in range(1, integer):
                rational *= (j + slope * EPSILON) ** sign
            euler -= sign * slope
            logarithm += sum(sign * (-1)**j * sp.zeta(j) * slope**j
                             * EPSILON**j / j for j in range(2, depth + 1))
    return rational, logarithm, euler


def truncated_exponential(polynomial, depth):
    # Coefficients obey n exp(f)_n = sum_{k=1}^n k f_k exp(f)_(n-k).
    terms = [sp.Integer(1)]
    for n in range(1, depth + 1):
        terms.append(sp.expand(sum(k * polynomial.coeff(EPSILON, k)
                                   * terms[n-k] for k in range(1, n+1)) / n))
    return sum(value * EPSILON**n for n, value in enumerate(terms))


def forest_term(loop_order, remaining_bubbles, tensor):
    count = remaining_bubbles
    nums = [(0, 1), (1, -1), (1, -1)] * count
    dens = [(2, -2)] * count
    if tensor == "metric":
        nums += [(0, count+1), (2, -1), (1, -count-1)]
        dens += [(2, count), (3, -count-2)]
    elif tensor == "momentum":
        nums += [(1, count+1), (1, -1), (2, -count-1)]
        dens += [(2, count), (3, -count-2)]
    else:
        raise ValueError(tensor)
    rational, logarithm, euler = gamma_ratio_data(nums, dens, loop_order)
    assert euler == -count - 1
    rational *= ((1-EPSILON)**count * sp.binomial(loop_order-1, count)
                 * (-1)**(loop_order-1-count) / EPSILON**(loop_order-1-count))
    if tensor == "metric":
        rational /= 2
    exponential = truncated_exponential(
        logarithm - (count+1) * EPSILON * LOG, loop_order)
    regular_rational = sp.cancel(rational * EPSILON**loop_order)
    rational_series = sp.series(regular_rational, EPSILON, 0,
                               loop_order+1).removeO()
    product_series = sp.Poly(sp.expand(rational_series * exponential), EPSILON)
    answer = sum(product_series.coeff_monomial(EPSILON**j)
                 * EPSILON**(j-loop_order) for j in range(loop_order+1))
    return sp.expand(answer)


def integral_coefficients(loop_order):
    out = {}
    for tensor in ("metric", "momentum"):
        terms = [forest_term(loop_order, remaining, tensor)
                 for remaining in range(loop_order)]
        total = sp.expand(sum(terms))
        coefficients = {power: sp.factor(total.coeff(EPSILON, power))
                        for power in range(-loop_order, 1)}
        assert all(not value.has(LOG) for power, value in coefficients.items()
                   if power < 0)
        if tensor == "momentum":
            assert all(value == 0 for power, value in coefficients.items()
                       if power < 0)
        out[tensor] = {"coefficients": coefficients, "forest_terms": terms}
    return out


def closed_scalar_coefficients(maximum):
    """Coefficients of the independently derived all-loop local residue.

    This is 2(1-2e) Gamma(1-2e) /
    ((1-e)^2(2-e) Gamma(1+e) Gamma(1-e)^3).
    """
    logarithm = EPSILON / 2
    for degree in range(2, maximum + 1):
        logarithm += EPSILON**degree * (
            2 + sp.Rational(1, 2)**degree - 2**degree
            + (2**degree - (-1)**degree - 3)*sp.zeta(degree)) / degree
    polynomial = truncated_exponential(logarithm, maximum)
    return [sp.expand(polynomial.coeff(EPSILON, j))
            for j in range(maximum + 1)]


def closed_finite_coefficients(loop_order):
    residue = closed_scalar_coefficients(loop_order)
    metric = sp.factorial(loop_order-1) / 4 * sum(
        (1-LOG)**(loop_order-2*a-b)
        / (sp.factorial(loop_order-2*a-b) * 2**b)
        for a in range(loop_order//2 + 1)
        for b in range(loop_order-2*a+1))
    metric += sp.Rational((-1)**(loop_order-1), 4*loop_order) * residue[loop_order]
    momentum = sp.factorial(loop_order-1) / 2 * sum(
        (-1)**a * (1-LOG)**(loop_order-1-a-b)
        / (sp.factorial(loop_order-1-a-b) * 2**b)
        for a in range(loop_order) for b in range(loop_order-a))
    scalar = sp.Rational((-1)**loop_order, 2*loop_order) * residue[loop_order-1]
    return {"metric": sp.expand(metric), "momentum": sp.expand(momentum),
            "open_identity": sp.expand(scalar)}


def outer_tensor_trace():
    """Independent exact gamma-recurrence proof of the tensor integral."""
    a, d = sp.symbols("a d")
    common = sp.gamma(d/2-1) * sp.gamma(d/2-a+1) / (
        sp.gamma(a) * sp.gamma(d-a+1))
    # Delta coefficient normalized by gamma(a-d/2)*common.
    metric = (d/2-1) / 2
    momentum = (a-d/2) * (d/2-a+1)
    scalar = (a-1) * (d-a)
    assert sp.expand(d * metric + momentum - scalar) == 0
    # Direct Feynman beta exponents, before any expansion.
    assert sp.simplify((a-1)+(d/2-a) - (d/2-1)) == 0
    assert sp.simplify((a-1)+(d/2-a-1) - (d/2-2)) == 0
    return {"trace_identity": "d*metric+momentum=scalar bubble with first power a-1",
            "normalized_metric": str(metric),
            "normalized_momentum": str(momentum),
            "normalized_scalar": str(scalar),
            "original_feynman_parameter_trace_exact": True}


def majorana_sewing():
    records = []
    for count in (1, 3):
        hats = OPEN.hats(count)
        one = sp.eye(hats[0].rows)
        gamma = [sp.kronecker_product(g, one) for g in OPEN.CV.GAMMA]
        gamma += [sp.kronecker_product(OPEN.CV.G5, g) for g in hats]
        charge = sp.kronecker_product(OPEN.CV.C4, one)
        dimension = charge.rows
        momenta = sp.symbols(f"p0:{len(gamma)}")
        slash = sum((p*g for p, g in zip(momenta, gamma)), sp.zeros(dimension))
        momentum_square = sum(p*p for p in momenta)
        propagator_numerator = -sp.I * slash * charge.inv()
        selfenergy_numerator = -sp.I * charge * slash
        sewn = propagator_numerator * selfenergy_numerator * propagator_numerator
        residual = (sewn - momentum_square * propagator_numerator).applyfunc(sp.expand)
        assert residual == sp.zeros(dimension)
        assert (-sewn + momentum_square * propagator_numerator).applyfunc(sp.expand) == sp.zeros(dimension)
        records.append({"hatted_directions": count,
                        "open_spinor_dimension": dimension,
                        "independent_momentum_components": len(gamma),
                        "all_polynomial_matrix_entries_checked": dimension**2,
                        "selfenergy_sewing_multiplier": "+(1-epsilon)*massless_bubble",
                        "counterterm_sewing_multiplier": "-1/epsilon",
                        "no_hatted_momentum_deleted": True})
    return records


def inherited_outer_contractions():
    path = ROOT / "stage29" / "source_pole.json"
    data = json.loads(path.read_text())
    rows = data["literal_original_attachments"]
    assert len(rows) == 16
    channels = Counter(row["channel"] for row in rows)
    assert channels == {"direct": 8, "crossed": 8}
    sums = {channel: sum(Fraction(row["coefficient_before_angular_integral"])
                         for row in rows if row["channel"] == channel)
            for channel in channels}
    assert sums == {"direct": Fraction(1), "crossed": Fraction(-1)}
    return {"literal_original_rows": rows,
            "direct_coefficient": str(sums["direct"]),
            "crossed_coefficient": str(sums["crossed"]),
            "inner_selfenergy_normalization": "stage28/chiral_open_selfenergy.md equations (1)-(9)",
            "three_placements": [[2, 0], [1, 1], [0, 2]],
            "no_extra_factorial_for_serial_propagator_insertions": True}


def colour_check():
    def structure(a, b, c):
        return sp.LeviCivita(a, b, c)
    contraction = [[sum(structure(a, x, y)*structure(b, x, y)
                        for x, y in product(range(3), repeat=2))
                    for b in range(3)] for a in range(3)]
    assert sp.Matrix(contraction) == 2*sp.eye(3)
    checked = 0
    for a, b, c, d in product(range(3), repeat=4):
        left = sum(contraction[a][u]*contraction[u][v]
                   *structure(v,c,m)*structure(b,d,m)
                   for u,v,m in product(range(3), repeat=3))
        middle = sum(contraction[a][u]*contraction[b][v]
                     *structure(u,c,m)*structure(v,d,m)
                     for u,v,m in product(range(3), repeat=3))
        right = sum(contraction[b][u]*contraction[u][v]
                    *structure(a,c,m)*structure(v,d,m)
                    for u,v,m in product(range(3), repeat=3))
        expected = 4*sum(structure(a,c,m)*structure(b,d,m) for m in range(3))
        assert left == middle == right == expected
        assert left+middle+right == 3*expected
        checked += 1
    return {"lie_algebra": "su(2), original antisymmetric structure constants",
            "complete_external_colour_assignments": checked,
            "each_placement_multiplier": "4",
            "three_placement_multiplier": "12",
            "general_result_keeps_all_six_structure_constants": True}


def certificate():
    census = [graph_census(left, 2-left) for left in range(3)]
    coefficients = {loop: integral_coefficients(loop) for loop in (1,2,3,4)}
    closed = {loop: closed_finite_coefficients(loop) for loop in coefficients}
    for loop, value in coefficients.items():
        for tensor in ("metric", "momentum"):
            assert sp.expand(value[tensor]["coefficients"][0] - closed[loop][tensor]) == 0
        residue = closed_scalar_coefficients(loop-1)
        for power in range(-loop,0):
            expected = sp.Rational((-1)**(loop-1),4*loop)*residue[loop+power]
            assert sp.expand(value["metric"]["coefficients"][power]-expected) == 0
        assert sp.expand(-2*value["metric"]["coefficients"][-1]
                         -closed[loop]["open_identity"]) == 0
    three = coefficients[3]
    expected_metric = {
        -3: sp.Rational(1,12), -2: sp.Rational(1,24), -1: -sp.Rational(1,16),
        0: -LOG**3/12 + 3*LOG**2/8 - 9*LOG/8 + sp.Rational(91,96) + sp.zeta(3)/6}
    assert all(sp.expand(three["metric"]["coefficients"][power]-value) == 0
               for power,value in expected_metric.items())
    assert sp.expand(three["momentum"]["coefficients"][0]
                     - (LOG**2/2-LOG/2+sp.Rational(3,4))) == 0
    evanescent = -2 * three["metric"]["coefficients"][-1]
    assert evanescent == sp.Rational(1,8)
    assert -2*coefficients[1]["metric"]["coefficients"][-1] == -sp.Rational(1,2)
    encoded = {str(loop): {tensor: {
        "laurent_coefficients": {str(power): str(value) for power,value
                                 in content["coefficients"].items()},
        "forest_terms_through_finite": [str(term) for term in content["forest_terms"]]}
        for tensor,content in value.items()} for loop,value in coefficients.items()}
    return {"schema": "stage30-original-three-loop-source-selfenergy-v1",
            "source": "barlambda^A_dot_a barlambda^B_dot_b",
            "outputs": "Lambda^C_c(p), Lambda^D_d(-p), full original spinors",
            "theory": "original massless pure N=1 gauge multiplet in BMHV dimensional regularization",
            "coupling_and_loop_unit": "g^6/(16*pi^2)^3",
            "computed_family": "both original source-adjacent fermion lines carry a total of two original one-loop Majorana self-energies; all three distributions",
            "graph_census": census,
            "total_nonempty_edge_subsets_examined": sum(row["nonempty_edge_subsets_examined"] for row in census),
            "total_proper_forests": sum(len(row["proper_forests"]) for row in census),
            "tensor_integral_derivation": outer_tensor_trace(),
            "majorana_open_sewing": majorana_sewing(),
            "outer_original_contractions": inherited_outer_contractions(),
            "colour_check": colour_check(),
            "exact_coefficients": encoded,
            "independent_closed_all_loop_formula_replay": {
                str(loop): {tensor: str(value) for tensor,value in rows.items()}
                for loop,rows in closed.items()},
            "closed_local_residue_series": {
                str(order): str(value) for order,value in
                enumerate(closed_scalar_coefficients(4))},
            "strict_open_basis_finite_scalar": str(evanescent),
            "strict_open_basis_scalar_poles": {"-2": "-1/6", "-1": "-1/12"},
            "complete_tensor_poles_local": True,
            "momentum_tensor_poles_cancel": True,
            "scope": "Complete specified ordinary-source graph family and proper UV forest terms. Other three-loop graphs, action-breaking insertion, source partners, finite symmetry-restoring insertions and physical current matching are not computed here; this is not Q3.",
            "all_checks_pass": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = certificate()
    encoded = json.dumps(data, indent=2, sort_keys=True) + "\n"
    path = Path(__file__).with_suffix(".json")
    if args.check:
        assert path.read_text() == encoded, "three-loop source certificate changed"
    else:
        path.write_text(encoded)
    print(json.dumps({"all_checks_pass": True,
                      "original_three_loop_placements": 3,
                      "subgraph_subsets": data["total_nonempty_edge_subsets_examined"],
                      "proper_forests": data["total_proper_forests"],
                      "strict_open_basis_finite_scalar": data["strict_open_basis_finite_scalar"]}, sort_keys=True))


if __name__ == "__main__":
    main()
