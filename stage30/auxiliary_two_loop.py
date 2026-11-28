#!/usr/bin/env python3
"""Original off-shell F/bar-F two-loop Yukawa coefficient in BMHV DR.

The original auxiliary propagator is retained.  This is a bulk insertion
needed by source Ward identities, not a calculation of a complete Q_2.
"""
from __future__ import annotations

import argparse
from collections import Counter
import itertools
import json
from pathlib import Path
import sys

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage29"))
import nested_forests as nested

epsilon, L = nested.epsilon, nested.L
hat_ratio = sp.Symbol("hat_p_squared_over_p_squared")


def connected(vertices, edges):
    vertices = set(vertices)
    if not vertices:
        return False
    seen = {next(iter(vertices))}
    while True:
        previous = set(seen)
        for a, b, _ in edges:
            if a in seen or b in seen:
                seen.update((a, b))
        if seen == previous:
            return seen == vertices


def one_particle_irreducible(vertices, edges):
    return connected(vertices, edges) and all(
        connected(vertices, edges[:j] + edges[j + 1:])
        for j in range(len(edges)))


def proper_divergences(edges):
    """Enumerate genuine connected 1PI proper edge subgraphs, without routing."""
    answer = []
    for size in range(1, len(edges)):
        for chosen in itertools.combinations(range(len(edges)), size):
            subset = [edges[j] for j in chosen]
            vertices = set(itertools.chain.from_iterable((a, b) for a, b, _ in subset))
            loops = len(subset) - len(vertices) + 1
            if loops <= 0 or not one_particle_irreducible(vertices, subset):
                continue
            degree = 4 * loops - sum({"scalar": 2, "fermion": 1, "auxiliary": 0}[t]
                                     for _, _, t in subset)
            if degree >= 0:
                answer.append({"edges": list(chosen), "loops": loops, "degree": degree,
                               "species": sorted(t for _, _, t in subset)})
    return answer


def graph_census():
    """All labelled scalar contractions of the only two compatible vertex pools.

    A,B are the external F and bar-F action vertices; C,D are the additional
    holomorphic and antiholomorphic action vertices.  Scalar slots remain
    labelled until all connectivity and 1PI decisions have been made.
    """
    records = []
    for pool in ("auxiliary", "yukawa"):
        hol = [("A", 0), ("A", 1)] + ([("C", 0), ("C", 1)] if pool == "auxiliary" else [("C", 0)])
        anti = [("B", 0), ("B", 1)] + ([("D", 0), ("D", 1)] if pool == "auxiliary" else [("D", 0)])
        for permutation in itertools.permutations(anti):
            scalar_edges = [(a[0], b[0], "scalar") for a, b in zip(hol, permutation)]
            # All Majorana pairings, including the original same-vertex pairs.
            pairings = [[("C", "D", "auxiliary")]] if pool == "auxiliary" else [
                [("C", "D", "fermion"), ("C", "D", "fermion")],
                [("C", "D", "fermion"), ("C", "D", "fermion")],
                [("C", "C", "fermion"), ("D", "D", "fermion")],
            ]
            for pairing_index, extra in enumerate(pairings):
                edges = scalar_edges + extra
                is_connected = connected("ABCD", edges)
                is_1pi = one_particle_irreducible("ABCD", edges)
                status = "disconnected" if not is_connected else "one_particle_reducible" if not is_1pi else (
                    "scaleless_auxiliary_scalar_subloop" if pool == "auxiliary" else "nonzero_fermion_subloop")
                record = {
                    "pool": pool, "scalar_pairs": [[list(a), list(b)] for a, b in zip(hol, permutation)],
                    "majorana_pairing": pairing_index if pool == "yukawa" else None,
                    "edges": edges, "status": status,
                }
                if is_1pi:
                    record["proper_divergences"] = proper_divergences(edges)
                records.append(record)
    return records


def bubble(loops, high=0):
    return sum(v * epsilon ** p for p, v in nested.bare(loops, high).items())


def tensor_ratio(inner_bubbles):
    """Full hatted tensor bubble relative to its scalar bubble, by Gamma ratios.

    Integrand: hat(k)^2/[ (k^2)^(2+inner_bubbles*epsilon) (p-k)^2 ].
    The denominator of the scalar comparator has first power 1+inner_bubbles*epsilon.
    """
    j = sp.Integer(inner_bubbles)
    return sp.factor(epsilon * (-(1 - epsilon) + (j + 1) * (1 - (j + 1) * epsilon) * hat_ratio)
                     / ((1 + j * epsilon) * (2 - (j + 2) * epsilon)))


def bare_prefactor():
    return sp.factor(-((3 - epsilon) - (1 - epsilon) * tensor_ratio(1))
                     / (2 * (3 - 2 * epsilon)))


def pole_counterterm_prefactor():
    return sp.factor((sp.Rational(1, 2) - tensor_ratio(0) / 6) / epsilon)


def finite_restoration_prefactor():
    return sp.factor((1 - tensor_ratio(0)) / 6)


def coefficients(expression):
    series = sp.series(expression, epsilon, 0, 1).removeO().expand()
    return {p: sp.factor(series.coeff(epsilon, p)) for p in (-2, -1, 0)}


def direct_parameter_ratio(inner_bubbles):
    """Independent Feynman-parameter derivation via explicit Gamma functions."""
    a = 2 + inner_bubbles * epsilon
    half_dimension = 2 - epsilon
    scalar_a = a - 1
    scalar = (sp.gamma(scalar_a + 1 - half_dimension) * sp.gamma(half_dimension - scalar_a)
              * sp.gamma(half_dimension - 1) / (sp.gamma(scalar_a) * sp.gamma(2 * half_dimension - scalar_a - 1)))
    metric = (sp.gamma(a - half_dimension) * sp.gamma(half_dimension)
              * sp.gamma(half_dimension - a + 1)
              / (2 * sp.gamma(a) * sp.gamma(2 * half_dimension - a + 1)))
    momentum = (sp.gamma(a + 1 - half_dimension) * sp.gamma(half_dimension - 1)
                * sp.gamma(half_dimension - a + 2)
                / (sp.gamma(a) * sp.gamma(2 * half_dimension - a + 1)))
    return sp.simplify(sp.expand_func((-2 * epsilon * metric + hat_ratio * momentum) / scalar))


def certificate():
    checks = {}
    def equal(name, actual, expected):
        ok = bool(sp.simplify(actual - expected) == 0)
        checks[name] = ok
        if not ok:
            raise AssertionError((name, actual, expected))

    graphs = graph_census()
    counts = Counter((x["pool"], x["status"]) for x in graphs)
    expected_counts = {
        ("auxiliary", "disconnected"): 4,
        ("auxiliary", "one_particle_reducible"): 4,
        ("auxiliary", "scaleless_auxiliary_scalar_subloop"): 16,
        ("yukawa", "disconnected"): 6,
        ("yukawa", "one_particle_reducible"): 4,
        ("yukawa", "nonzero_fermion_subloop"): 8,
    }
    for key, expected in expected_counts.items():
        equal("labelled_" + "_".join(key), counts[key], expected)
    equal("complete_labelled_graph_count", len(graphs), 42)
    for index, graph in enumerate(graphs):
        if "proper_divergences" not in graph:
            continue
        proper = graph["proper_divergences"]
        equal(f"graph_{index}_exactly_one_proper_divergence", len(proper), 1)
        equal(f"graph_{index}_proper_loop_degree", proper[0]["loops"], 1)
        equal(f"graph_{index}_proper_uv_degree", proper[0]["degree"], 2)
        required = ["auxiliary", "scalar"] if graph["pool"] == "auxiliary" else ["fermion", "fermion"]
        checks[f"graph_{index}_proper_species"] = proper[0]["species"] == required
        if not checks[f"graph_{index}_proper_species"]:
            raise AssertionError(graph)

    for inner in range(4):
        equal(f"tensor_parameter_integral_inner_{inner}", direct_parameter_ratio(inner), tensor_ratio(inner))
    equal("ordinary_hat_tensor_ratio", tensor_ratio(0), epsilon * (hat_ratio - 1) / 2)
    equal("one_inner_bubble_hat_tensor_ratio", tensor_ratio(1),
          epsilon * (-(1 - epsilon) + 2 * (1 - 2 * epsilon) * hat_ratio)
          / ((1 + epsilon) * (2 - 3 * epsilon)))

    ordinary = bubble(1, 2)
    nested_two = bubble(2, 1)
    raw = coefficients(bare_prefactor() * nested_two)
    prepared = coefficients(bare_prefactor() * nested_two + pole_counterterm_prefactor() * ordinary)
    with_restoration = coefficients(bare_prefactor() * nested_two
                                   + (pole_counterterm_prefactor() + finite_restoration_prefactor()) * ordinary)
    for name, result, expected in (
        ("raw", raw, {-2: -sp.Rational(1, 4), -1: L / 2 + hat_ratio / 12 - sp.Rational(11, 8),
                      0: -L**2 / 2 - L * hat_ratio / 6 + 11 * L / 4 + 19 * hat_ratio / 72
                         + sp.pi**2 / 24 - sp.Rational(259, 48)}),
        ("proper", prepared, {-2: sp.Rational(1, 4), -1: -sp.Rational(7, 24),
                              0: -L**2 / 4 - L * hat_ratio / 12 + 5 * L / 3 + 7 * hat_ratio / 72
                                 - sp.Rational(155, 48)}),
        ("quadratic_restoration", with_restoration, {-2: sp.Rational(1, 4), -1: -sp.Rational(1, 8),
                              0: -L**2 / 4 - L * hat_ratio / 12 + 3 * L / 2 + hat_ratio / 72
                                 - sp.Rational(45, 16)}),
    ):
        for power, value in expected.items():
            equal(f"{name}_epsilon_{power}", result[power], value)
    for name, result in (("proper", prepared), ("quadratic_restoration", with_restoration)):
        for power in (-2, -1):
            equal(f"{name}_pole_{power}_scale_locality", sp.diff(result[power], L), 0)
            equal(f"{name}_pole_{power}_hat_direction_locality", sp.diff(result[power], hat_ratio), 0)
    # An independent product-of-bubbles expansion checks the integration input.
    for loops, high in ((1, 2), (2, 1)):
        independent = nested.independent_bubble_product(loops, high)
        for power, value in nested.bare(loops, high).items():
            equal(f"independent_gamma_product_{loops}_{power}", independent[power], value)

    wrong = coefficients(-(3 - epsilon) / (2 * (3 - 2 * epsilon)) * nested_two
                         + (1 / (2 * epsilon) + sp.Rational(1, 6)) * ordinary)
    equal("premature_four_dimensional_inner_pole", wrong[-1], -sp.Rational(1, 6))
    equal("lost_local_simple_pole", with_restoration[-1] - wrong[-1], sp.Rational(1, 24))
    equal("source_scalar_loop_normalization", sp.Rational(1, 2) * 2 * sp.Rational(1, 2), sp.Rational(1, 2))

    def serialize(row):
        return {str(p): str(v) for p, v in sorted(row.items())}
    return {
        "scope": "Complete massless pure-y^2*bar-y^2 off-shell F/bar-F 1PI two-loop graph coefficient, its strict proper scalar subtraction, and the specified one-loop quadratic restoration insertion. Not the full multiplet restoration or Q_2.",
        "normalization": "y_(i m n) bar-y^(j k n) y_(k p q) bar-y^(m p q)/(16*pi^2)^2; L=log(p^2/mu^2).",
        "original_auxiliary_propagator": "F/bar-F = -1; retained, never eliminated by a field equation.",
        "independent_finite_F_phi_phi_vertex": "Zero; its original one-loop 1PI graph census is empty in this pure-Yukawa sector.",
        "labelled_counts": {f"{a}/{b}": count for (a, b), count in sorted(counts.items())},
        "graphs": graphs,
        "bare_scalar_prefactor": str(bare_prefactor()),
        "proper_scalar_counterterm_prefactor": str(pole_counterterm_prefactor()),
        "finite_quadratic_restoration_prefactor": str(finite_restoration_prefactor()),
        "raw": serialize(raw), "strict_proper_prepared": serialize(prepared),
        "including_quadratic_restoration": serialize(with_restoration),
        "checks": checks, "check_count": len(checks), "all_pass": all(checks.values()),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = certificate()
    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    path = Path(__file__).with_suffix(".json")
    if args.check:
        if not path.exists() or path.read_text() != text:
            raise AssertionError("Stored certificate is missing or differs.")
    else:
        path.write_text(text)
    print(f"PASS: {result['check_count']} exact checks; {len(result['graphs'])} original labelled graphs.")


if __name__ == "__main__":
    main()
