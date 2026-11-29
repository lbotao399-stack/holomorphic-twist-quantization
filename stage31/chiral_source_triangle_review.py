#!/usr/bin/env python3
"""Independent full tensor, source-forest and Gamma review of classes 0/13."""
from __future__ import annotations

import argparse
import importlib.util
import itertools
import json
from pathlib import Path

import sympy as s

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location(
    "independent_primitive_boundaries", HERE/"chiral_primitive_review.py")
BOUNDARY = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(BOUNDARY)
epsilon, hat_ratio = BOUNDARY.e, BOUNDARY.h
logarithm = s.Symbol("log_p_squared_over_mu_squared")
variables = BOUNDARY.x, BOUNDARY.y, BOUNDARY.z, BOUNDARY.t, BOUNDARY.w


def index_contraction(metric_pairs, kind):
    """Contract each metric as delta - p*p, with exact sector traces.

    No spinor state or output column is contracted. For the mixed rank-two
    tensor, external indices 2 and 3 are retained and their unique factor
    hat(p)_M bar(p)_N is removed only after the full tensor is determined.
    """
    initial = ((0, 1),) if kind == "hat_dot_mixed" else ((0, 1), (2, 3))
    sectors = ("hat", "hat", "hat", "bar") if kind == "hat_dot_mixed" else (
        "bar", "bar", "hat", "hat")
    external = {2, 3} if kind == "hat_dot_mixed" else set()
    unpaired = [index for index in range(4)
                if all(index not in pair for pair in metric_pairs)]
    total = s.Integer(0)
    for use_delta in itertools.product((False, True), repeat=len(metric_pairs)):
        parent = list(range(4))
        def find(index):
            while parent[index] != index:
                index = parent[index]
            return index
        def union(first, second):
            parent[find(first)] = find(second)
        for first, second in initial:
            union(first, second)
        powers = list(unpaired)
        sign = s.Integer(1)
        for pair, selected in zip(metric_pairs, use_delta):
            if selected:
                union(*pair)
            else:
                powers.extend(pair)
                sign = -sign
        groups = {}
        for index in range(4):
            groups.setdefault(find(index), []).append(index)
        value = sign
        for members in groups.values():
            sector = {sectors[index] for index in members}
            if len(sector) != 1:
                value = 0
                break
            sector = next(iter(sector))
            power = sum(powers.count(index) for index in members)
            outside = external.intersection(members)
            if outside:
                assert len(outside) == 1 and power == 1
            elif power == 0:
                value *= -2*epsilon if sector == "hat" else 4
            elif power == 2:
                value *= hat_ratio if sector == "hat" else 1-hat_ratio
            else:
                raise AssertionError((metric_pairs, kind, members, power))
        total += value
    return s.expand(total)


def contracted_moment(sequence, kind):
    x, y, z, t, w = variables
    gram = s.Matrix([
        [x, (x+z-w)/2, (y-x-1)/2],
        [(x+z-w)/2, z, (t-z-1)/2],
        [(y-x-1)/2, (t-z-1)/2, 1],
    ])
    vectors = (s.Matrix([1, 0, 0]), s.Matrix([1, -1, 0]), s.Matrix([0, -1, -1]))
    momenta = [vectors[index] for index in sequence]
    means = [(vector.T*gram*s.Matrix([0, 0, 1]))[0] for vector in momenta]
    covariance = {
        (first, second): (momenta[first].T*gram*momenta[second])[0]
        - means[first]*means[second]
        for first, second in itertools.combinations(range(4), 2)}
    dimension = 3-2*epsilon
    pairings = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
    traces = s.Matrix([covariance[first]*covariance[second]
                       for first, second in pairings])
    matrix = s.Matrix(3, 3, lambda row, column:
                      dimension**2 if row == column else dimension)
    fourth = matrix.inv()*traces
    value = s.prod(means)*index_contraction((), kind)
    for pair, coefficient in covariance.items():
        value += coefficient/dimension*index_contraction((pair,), kind)*s.prod(
            means[index] for index in range(4) if index not in pair)
    value += sum(fourth[index]*index_contraction(pairing, kind)
                 for index, pairing in enumerate(pairings))
    return value


def angular_polynomial(name):
    if name == "holomorphic_source_triangle":
        value = (
            contracted_moment((0, 1, 2, 2), "hat_dot_mixed")
            - contracted_moment((0, 2, 1, 2), "hat_dot_mixed")
            + contracted_moment((1, 2, 0, 2), "hat_dot_mixed"))
    else:
        value = -contracted_moment((0, 1, 2, 2), "bar_dot_hat_dot")
    return s.Poly(value, *variables)


def scalar_boundary(indices):
    if indices[-1] >= 0:
        return BOUNDARY.boundary(indices)
    # Only one central numerator occurs. Integrate its exact three terms
    # k^2 + r^2 - 2 k.r as scalar and vector bubble products.
    a, b, c, d, f = indices
    assert f == -1 and min(a, b, c, d) > 0
    half = 2-epsilon
    result = {}
    BOUNDARY.add(result, BOUNDARY.multiply(
        BOUNDARY.bubble(a-1, b), BOUNDARY.bubble(c, d)))
    BOUNDARY.add(result, BOUNDARY.multiply(
        BOUNDARY.bubble(a, b), BOUNDARY.bubble(c-1, d)))
    vector_factor = -2*(half-a)*(half-c)/(
        (2*half-a-b)*(2*half-c-d))
    BOUNDARY.add(result, BOUNDARY.multiply(
        BOUNDARY.bubble(a, b), BOUNDARY.bubble(c, d)), vector_factor)
    return {signature: s.cancel(value) for signature, value in result.items()}


def laurent(products, loops):
    total = {power: s.Integer(0) for power in (-3, -2, -1, 0)}
    for signature, rational in products.items():
        assert sum(slope*power for slope, power in signature) == loops
        numerator, denominator = s.fraction(s.cancel(epsilon**3*rational))
        numerator, denominator = s.Poly(numerator, epsilon), s.Poly(denominator, epsilon)
        assert denominator.nth(0) != 0
        coefficients = []
        for degree in range(4):
            coefficients.append(s.expand(
                (numerator.nth(degree)-sum(
                    denominator.nth(j)*coefficients[degree-j] for j in range(1, degree+1)))
                / denominator.nth(0)))
        quadratic = s.zeta(2)*sum(power*slope**2 for slope, power in signature)/2
        cubic = -s.zeta(3)*sum(power*slope**3 for slope, power in signature)/3
        gamma_scale = [
            1, -loops*logarithm,
            loops**2*logarithm**2/2+quadratic,
            -s.Rational(loops**3, 6)*logarithm**3-loops*logarithm*quadratic+cubic]
        for degree in range(4):
            total[degree-3] += sum(coefficients[degree-j]*gamma_scale[j]
                                   for j in range(degree+1))
    return {power: s.factor(value) for power, value in total.items()}


def integral(name, published):
    polynomial = angular_polynomial(name)
    target = {tuple(row["indices"]): s.sympify(row["angular_coefficient"])
              for row in published["angular_monomials"]}
    assert len(polynomial.terms()) == len(target) == 60
    total = {}
    negative_central = []
    ledger = []
    for powers, coefficient in polynomial.terms():
        indices = tuple(start-power for start, power in zip((1, 1, 1, 2, 1), powers))
        coefficient = s.factor(coefficient)
        assert s.cancel(coefficient-target[indices]) == 0, (name, indices)
        if min(indices) > 0:
            assert indices == (1, 1, 1, 1, 1)
            value = BOUNDARY.master()
        else:
            value = scalar_boundary(indices)
        if indices[-1] < 0:
            negative_central.append(indices)
        BOUNDARY.add(total, value, coefficient)
        ledger.append({"indices": indices, "independent_angular_coefficient": str(coefficient)})
    total = {signature: s.factor(s.cancel(value)) for signature, value in total.items()}
    total = {signature: value for signature, value in total.items() if value != 0}
    reference = {
        tuple((s.Integer(c), s.Integer(p)) for c, p in row["signature"]):
        s.sympify(row["coefficient"]) for row in published["all_epsilon_Gamma_coefficients"]}
    assert set(total) == set(reference)
    for signature, value in total.items():
        assert s.cancel(value-reference[signature]) == 0
        assert not value.atoms(s.Float)
    bare = laurent(total, 2)
    strict = {power: s.Integer(0) for power in (-3, -2, -1, 0)}
    if name == "mixed_source_triangle":
        strict = laurent({
            ((-2, -1), (-1, 2), (1, 1)):
            (hat_ratio-1)/(2*epsilon*(1-2*epsilon))}, 1)
    prepared = {power: s.factor(bare[power]+strict[power]) for power in bare}
    for label, result in (("bare", bare), ("strict_proper_cograph", strict), ("prepared", prepared)):
        for power, value in result.items():
            assert s.expand(value-s.sympify(published["Laurent_coefficients"][label][str(power)])) == 0
    expected = (
        (12*s.zeta(3)-29+(12*s.zeta(3)-9)*hat_ratio)/60
        if name == "holomorphic_source_triangle" else
        s.Rational(1, 24)+hat_ratio*logarithm/2
        +(24*s.zeta(3)-73)*hat_ratio/60
        +(12*s.zeta(3)-9)*hat_ratio**2/60)
    assert s.expand(prepared[0]-expected) == 0
    assert prepared[-1] == (0 if name == "holomorphic_source_triangle" else -s.Rational(1, 4))
    assert prepared[-2] == prepared[-3] == 0
    return {
        "independent_angular_monomials": ledger,
        "negative_central_integrals_factorized_directly": negative_central,
        "exact_Gamma_products": [
            {"signature": [[str(c), str(p)] for c, p in signature],
             "rational_coefficient": str(total[signature])}
            for signature in sorted(total)],
        "Laurent_coefficients": {
            label: {str(power): str(value) for power, value in result.items()}
            for label, result in (("bare", bare), ("strict_proper_cograph", strict),
                                  ("prepared", prepared))},
        "overall_strict_source_counterterm":
            "0" if name == "holomorphic_source_triangle" else "+1/(4 epsilon)",
        "finite_coefficient_after_overall_strict_subtraction": str(expected),
        "all_exact_Gamma_and_Laurent_coefficients_match": True}


def forest_derivation():
    # The mixed one-loop source has two independent Majorana slot choices
    # per Yukawa vertex, two original vertex halves, two propagators, and
    # the original antiholomorphic minus. It is a one-fermion source.
    source_factor = 2**2*s.Rational(1, 2)**2*(-s.I)**2*(-1)
    assert source_factor == 1
    dimension = 4-2*epsilon
    mixed_leading = -4/dimension
    holomorphic_leading = 2*epsilon/dimension
    assert mixed_leading.subs(epsilon, 0) == -1
    assert holomorphic_leading.subs(epsilon, 0) == 0
    # The original complete hatted cograph moment. Its metric and mean
    # beta integrals coincide before the pole counterterm is multiplied.
    hatted_moment = (
        (hat_ratio-1)*s.gamma(1+epsilon)*s.gamma(2-epsilon)*s.gamma(1-epsilon)
        / s.gamma(3-2*epsilon))
    wanted = (
        (hat_ratio-1)*s.gamma(1+epsilon)*s.gamma(1-epsilon)**2
        / (2*(1-2*epsilon)*s.gamma(1-2*epsilon)))
    assert s.simplify(s.expand_func(hatted_moment/wanted)) == 1
    return {
        "mixed_original_source_vertex_factor": str(source_factor),
        "mixed_leading_angular_factor": str(mixed_leading),
        "holomorphic_leading_angular_factor": str(holomorphic_leading),
        "mixed_source_pole": "-1/epsilon",
        "actual_mixed_source_counterterm": "+1/epsilon",
        "holomorphic_strict_source_counterterm": "0",
        "complete_outer_hatted_moment": str(wanted),
        "source_counterterm_Majorana_half": "none; this is a one-fermion source",
        "finite_source_normalization": "zero independent homogeneous finite source counterterm",
        "bulk_restoring_exclusion":
            "Each selected ordinary flavour occurs only in its source-triangle topology. "
            "A kinetic restoring insertion expands into a distinct bulk-selfenergy class. "
            "No finite Yukawa restoring vertex exists in the inherited gaugeless normalization; "
            "the quartic scalar vertex cannot make a 1PI insertion with this bilinear source/output."}


def certificate():
    published = json.loads((HERE/"chiral_source_triangle_sources.json").read_text())
    coverage = json.loads((HERE/"chiral_same_scalar_edge.json").read_text())[
        "ordinary_source_class_coverage"]["classes"]
    unique_flavours = {}
    for name, flavour in published["source_flavour_tensors"].items():
        matching = [row for row in coverage if row["open_flavour_tensor"] == flavour]
        assert len(matching) == 1 and matching[0]["labelled_matchings"] == 96
        proper = matching[0]["proper_ultraviolet_candidates"]
        assert len(proper) == 1 and proper[0]["role"] == "source"
        unique_flavours[name] = {
            "pool_index": matching[0]["pool_index"],
            "class_index": matching[0]["class_index"],
            "unique_selected_flavour_in_complete_census": True,
            "no_bulk_selfenergy_with_the_same_flavour": True,
        }
    results = {}
    for name, row in published["integrated_kernels"].items():
        results[name] = integral(name, row)
        print("PASS independent source triangle:", name, flush=True)
    return {
        "schema": "stage31-independent-chiral-source-triangle-review-v1",
        "source_forest_signs": forest_derivation(),
        "finite_kinetic_restoration_flavour_exclusion": unique_flavours,
        "families": results,
        "independence":
            "No primary source or integral module is imported. Tensor coefficients use exact "
            "metric-index contraction enumeration with barred/hatted dimensions retained. "
            "Negative central powers are evaluated as scalar/vector bubble products. "
            "Other scalar boundaries reuse the separate independent primitive reviewer. "
            "Gamma series use independent polynomial division.",
        "limits":
            "This checks two ordinary source classes and their strict source forests, not their "
            "full physical source-Ward recovery or physical Q2/Q3. The literal original Wick census "
            "and original full-spinor replay are supplied by the primary certificate.",
        "all_checks_pass": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = certificate()
    encoded = json.dumps(result, indent=2, sort_keys=True)+"\n"
    target = Path(__file__).with_suffix(".json")
    if args.check:
        assert target.read_text() == encoded, "Source-triangle independent review changed"
    else:
        target.write_text(encoded)
    print(json.dumps({
        "all_checks_pass": True, "independent_angular_monomials": 120,
        "independent_families": 2, "mixed_overall_source_pole": "-1/(4 epsilon)",
        "exact_Gamma_products_checked": sum(
            len(row["exact_Gamma_products"]) for row in result["families"].values())}),
        flush=True)


if __name__ == "__main__":
    main()
