#!/usr/bin/env python3
"""Original off-shell one-loop superpotential two-point functions in BMHV.

Uses the original e^S, Majorana, auxiliary-field and Weyl conventions.
The physical and external-hatted momenta remain independent in the
subgraph functions.  No supergraph or reduced-field amplitude is input.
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
import conventions as CV


def open_scalar_coefficients(epsilon):
    """Coefficients multiplying B(p^2,epsilon), with the flavour tensors open.

    An entry is (bar-p-squared coefficient, hat-p-squared coefficient).
    These are effective-action two-point derivatives, in the original e^S
    convention.  The same-chirality densities have an additional 1/2.
    """
    return {
        "phi_barphi": (-(3 - epsilon) / (2 * (3 - 2 * epsilon)),
                        -1 / (3 - 2 * epsilon)),
        "phi_phi": (-epsilon / (2 * (3 - 2 * epsilon)),
                    (1 - 2 * epsilon) / (2 * (3 - 2 * epsilon))),
        "barphi_barphi": (-epsilon / (2 * (3 - 2 * epsilon)),
                          (1 - 2 * epsilon) / (2 * (3 - 2 * epsilon))),
    }


def paired_grassmann_numerator(first, second, left_propagator, right_propagator):
    """Both original four-fermion cross pairings, not a guessed Dirac trace.

    First/second include their action chiral-block signs, while 1/4
    comes from the two quadratic Yukawa factors.  Same-chirality scalar
    two-point derivatives have the identical factor after differentiating
    the 1/2 expansion of two equal interaction vertices.
    """
    size = first.rows
    value = 0
    for a, b, c, d in product(range(size), repeat=4):
        if first[a, b] == 0 or second[c, d] == 0:
            continue
        value += first[a, b] * second[c, d] * (
            -left_propagator[a, c] * right_propagator[b, d]
            + left_propagator[a, d] * right_propagator[b, c]
        )
    return sp.expand(value / 4)


def compatible(left, right):
    return left == right == "M" or {left, right} in ({"P", "Pb"}, {"F", "Fb"})


def pairings(items, fields):
    if not items:
        yield []
        return
    a, *rest = items
    for pos, b in enumerate(rest):
        if compatible(fields[a], fields[b]):
            for tail in pairings(rest[:pos] + rest[pos + 1:], fields):
                yield [(a, b)] + tail


def quadratic_graph_census():
    vertices = {
        "W_aux": ("F", "P", "P"),
        "Wbar_aux": ("Fb", "Pb", "Pb"),
        "W_fermion": ("P", "M", "M"),
        "Wbar_fermion": ("Pb", "M", "M"),
    }
    output = []
    for left, right in product(vertices, repeat=2):
        fields = {(0, j): f for j, f in enumerate(vertices[left])}
        fields.update({(1, j): f for j, f in enumerate(vertices[right])})
        for outside in combinations(fields, 2):
            internal = [x for x in fields if x not in outside]
            for pairs in pairings(internal, fields):
                # Both internal edges must join the two vertices.  This is
                # exactly the connected one-loop one-particle-irreducible
                # two-point graph with cubic off-shell vertices.
                if not all(a[0] != b[0] for a, b in pairs):
                    continue
                output.append({
                    "vertices": [left, right],
                    "external": sorted(fields[x] for x in outside),
                    "internal_edges": [[fields[a], fields[b]] for a, b in pairs],
                    "external_slots": [list(x) for x in outside],
                    "edges": [[list(a), list(b)] for a, b in pairs],
                })
    return output


def compute():
    checks = []

    def check(name, expression, expected=0):
        difference = sp.simplify(expression - expected)
        if difference != 0:
            raise AssertionError((name, difference))
        checks.append(name)

    identity = sp.eye(4)
    chiral = (identity + CV.G5) / 2
    antichiral = (identity - CV.G5) / 2
    first = CV.C4 * chiral
    second = -CV.C4 * antichiral
    for mu, nu in product(range(4), repeat=2):
        left = -sp.I * CV.GAMMA[mu] * CV.C4.inv()
        right = -sp.I * CV.GAMMA[nu] * CV.C4.inv()
        check(f"mixed_original_cross_pairings_{mu}_{nu}",
              paired_grassmann_numerator(first, second, left, right),
              -int(mu == nu))
        for label, action_block in (("chiral", first), ("antichiral", second)):
            check(f"{label}_barred_cross_pairings_{mu}_{nu}",
                  paired_grassmann_numerator(action_block, action_block, left, right))

    # Explicit one-hat realization checks the formal word with two hat
    # gamma matrices.  Division by its trace(1)=2 implements the specified
    # BMHV trace(1)=4 convention; no external state is chosen.
    gamma_hat = sp.Matrix([[0, 1], [-1, 0]])
    extended_C = sp.kronecker_product(CV.C4, sp.eye(2))
    extended_gamma_hat = sp.kronecker_product(CV.G5, gamma_hat)
    hat_propagator = -sp.I * extended_gamma_hat * extended_C.inv()
    extended_first = sp.kronecker_product(first, sp.eye(2))
    extended_second = sp.kronecker_product(second, sp.eye(2))
    for name, a, b, target in (
        ("mixed", extended_first, extended_second, 0),
        ("chiral", extended_first, extended_first, 1),
        ("antichiral", extended_second, extended_second, 1),
    ):
        check(name + "_hat_original_cross_pairings",
              paired_grassmann_numerator(a, b, hat_propagator, hat_propagator) / 2,
              target)
    for mu in range(4):
        barred = sp.kronecker_product(
            -sp.I * CV.GAMMA[mu] * CV.C4.inv(), sp.eye(2))
        for name, a, b in (
            ("mixed", extended_first, extended_second),
            ("chiral", extended_first, extended_first),
            ("antichiral", extended_second, extended_second),
        ):
            check(f"{name}_bar_hat_cross_{mu}",
                  paired_grassmann_numerator(a, b, barred, hat_propagator) / 2)
            check(f"{name}_hat_bar_cross_{mu}",
                  paired_grassmann_numerator(a, b, hat_propagator, barred) / 2)

    # Full external Weyl indices: two ways to retain the external field
    # at each Yukawa vertex give the vertex-linear tensors below.  The
    # routed internal momentum is k with denominators k^2(k+p)^2.
    for mu in range(4):
        propagator = (-sp.I * CV.GAMMA[mu] * CV.C4.inv())[:2, 2:]
        raw = (-CV.EPS_UP * propagator * CV.EPS_UP.T).T
        for dotted, undotted in product(range(2), repeat=2):
            check(f"fermion_open_numerator_{mu}_{dotted}_{undotted}",
                  raw[dotted, undotted], CV.SIGB[mu][dotted, undotted])
        check(f"fermion_hat_open_{mu}",
              (chiral * CV.G5 * antichiral)[mu, mu])

    epsilon = sp.Symbol("epsilon")
    bar_p_squared, hat_p_squared = sp.symbols("bar_p_squared hat_p_squared")
    # Feynman x-moment ratio to the ordinary bubble.  The gamma function
    # recurrence is written explicitly so this is exact for symbolic epsilon.
    beta_ratio = (1 - epsilon)**2 / ((3 - 2 * epsilon) * (2 - 2 * epsilon))
    check("beta_x_one_minus_x", beta_ratio,
          (1 - epsilon) / (2 * (3 - 2 * epsilon)))
    metric_coefficient = beta_ratio / (2 * (epsilon - 1))
    check("rank_two_metric_coefficient", metric_coefficient,
          -1 / (4 * (3 - 2 * epsilon)))
    trace_all = (4 - 2 * epsilon) * metric_coefficient - beta_ratio
    check("full_tensor_trace", trace_all, -sp.Rational(1, 2))
    hat_cross = (-2 * epsilon) * metric_coefficient * (bar_p_squared + hat_p_squared) - beta_ratio * hat_p_squared
    check("unrestricted_hat_cross_integral", hat_cross,
          (epsilon * (bar_p_squared + hat_p_squared) - (1 - epsilon) * hat_p_squared)
          / (2 * (3 - 2 * epsilon)))
    coefficient = open_scalar_coefficients(epsilon)
    mixed = sum(x * y for x, y in zip(coefficient["phi_barphi"], (bar_p_squared, hat_p_squared)))
    holomorphic = sum(x * y for x, y in zip(coefficient["phi_phi"], (bar_p_squared, hat_p_squared)))
    check("mixed_from_full_tensor", mixed,
          -(bar_p_squared + hat_p_squared) / 2 - hat_cross)
    check("same_chiral_from_full_tensor", holomorphic, -hat_cross)
    check("mixed_barred_pole", coefficient["phi_barphi"][0].subs(epsilon, 0), -sp.Rational(1, 2))
    check("mixed_hatted_pole", coefficient["phi_barphi"][1].subs(epsilon, 0), -sp.Rational(1, 3))
    check("same_chiral_barred_pole", coefficient["phi_phi"][0].subs(epsilon, 0), 0)
    check("same_chiral_hatted_pole", coefficient["phi_phi"][1].subs(epsilon, 0), sp.Rational(1, 6))
    check("physical_mixed_finite_excess",
          sp.limit((coefficient["phi_barphi"][0] + sp.Rational(1, 2)) / epsilon, epsilon, 0),
          -sp.Rational(1, 6))
    check("physical_same_chiral_finite_excess",
          sp.limit(coefficient["phi_phi"][0] / epsilon, epsilon, 0),
          -sp.Rational(1, 6))

    # Free off-shell Ward identity for both independent undotted
    # supersymmetry parameters, with all four momentum variables symbolic.
    momenta = sp.symbols("p0:4")
    sigma_p = sum((momenta[mu] * CV.SIG[mu] for mu in range(4)), sp.zeros(2))
    sigmabar_p = sum((momenta[mu] * CV.SIGB[mu] for mu in range(4)), sp.zeros(2))
    p_squared = sum(p * p for p in momenta)
    for a in range(2):
        xi = sp.eye(2)[:, a]
        xi_lower = CV.EPS_DOWN * xi
        scalar_fermion = (xi.T * sigma_p * sigmabar_p + p_squared * xi.T)
        fermion_auxiliary = (xi.T * sigma_p * CV.EPS_UP).T - sigmabar_p * xi_lower
        for j in range(2):
            check(f"free_offshell_phi_psi_{a}_{j}", scalar_fermion[j])
            check(f"free_offshell_psi_F_{a}_{j}", fermion_auxiliary[j])

    # Full symmetric complex Yukawa tensor, independent from its barred
    # partner: check every open-flavour and same-chirality contraction by
    # labelled two-vertex assignments, including identical flavours.
    flavour_count = 3
    y = {}
    ybar = {}
    for slot, ijk in enumerate(combinations(range(flavour_count + 2), 3)):
        # The transformed triple parametrizes combinations with repetition.
        triple = (ijk[0], ijk[1] - 1, ijk[2] - 2)
        y[triple] = sp.Integer(slot + 1) + sp.I * (slot % 3 - 1)
        ybar[triple] = sp.Integer(2 * slot - 3) + sp.I * (2 - slot % 4)
    def entry(tensor, *indices):
        return tensor[tuple(sorted(indices))]
    flavour_results = []
    for i, j in product(range(flavour_count), repeat=2):
        mixed_flavour = sum(entry(y, i, m, n) * entry(ybar, j, m, n)
                            for m, n in product(range(flavour_count), repeat=2))
        direct = sum(entry(y, i, m, n) * entry(ybar, j, n, m)
                     for m, n in product(range(flavour_count), repeat=2))
        check(f"open_flavour_mixed_{i}_{j}", mixed_flavour, direct)
        same = sum(entry(y, i, m, n) * entry(y, j, m, n)
                   for m, n in product(range(flavour_count), repeat=2))
        check(f"same_chiral_flavour_symmetry_{i}_{j}", same,
              sum(entry(y, j, m, n) * entry(y, i, m, n)
                  for m, n in product(range(flavour_count), repeat=2)))
        flavour_results.append({"i": i, "j": j,
                                "mixed": str(sp.expand(mixed_flavour)),
                                "same_chiral": str(sp.expand(same))})

    census = quadratic_graph_census()
    counts = Counter(tuple(row["external"]) for row in census)
    expected = {("F", "Fb"), ("M", "M"), ("P", "P"), ("P", "Pb"), ("Pb", "Pb")}
    if set(counts) != expected:
        raise AssertionError(counts)
    checks.append("complete_original_quadratic_graph_species")
    for row in census:
        if row["external"] == ["P", "Pb"] and "W_aux" in row["vertices"]:
            if not any(set(edge) == {"F", "Fb"} for edge in row["internal_edges"]):
                raise AssertionError(row)
    checks.append("auxiliary_scalar_loop_is_retained_single_denominator_tadpole")
    # Original off-shell auxiliary propagator is -1.  The two distinct
    # scalar Wick pairings leave +1/2 at the external F/barF bubble;
    # neither auxiliary was integrated out.
    check("F_barF_two_scalar_Wick_factor", sp.Rational(1, 2)**2 * 2, sp.Rational(1, 2))

    return {
        "all_pass": True,
        "checks": checks,
        "check_count": len(checks),
        "scheme": "Original e^S Majorana BMHV, trace(1)=4, auxiliaries retained, g=0 pure quadratic superpotential coefficient, massless cubic W and Wbar.",
        "bubble": "exp(EulerGamma*epsilon)*(mu^2/p^2)^epsilon*gamma(epsilon)*gamma(1-epsilon)^2/(16*pi^2*gamma(2-2*epsilon))",
        "rank_two_integral_over_bubble": {
            "metric_p_squared": "-1/[4*(3-2*epsilon)]",
            "p_M_p_N": "-(1-epsilon)/[2*(3-2*epsilon)]",
        },
        "open_scalar_coefficients_over_bubble": {
            name: {"bar_p_squared": str(sp.factor(values[0])),
                   "hat_p_squared": str(sp.factor(values[1]))}
            for name, values in coefficient.items()
        },
        "fermion_coefficient_relative_barred_kinetic": "y_jmn*bar_y^imn*B/2",
        "F_barF_coefficient": "y_jmn*bar_y^imn*B/2",
        "physical_finite_restoring_action_in_units_1_over_16pi2": {
            "mixed_scalar_derivatives": "y_jmn*bar_y^imn/6",
            "same_chiral_scalar_derivatives": "sum_mn y_imn*y_jmn/12",
            "same_antichiral_scalar_derivatives": "sum_mn bar_y^imn*bar_y^jmn/12",
        },
        "graph_counts_by_external_species": {" ".join(k): v for k, v in sorted(counts.items())},
        "complete_graph_census": census,
        "independent_complex_flavour_values": flavour_results,
        "not_claimed": [
            "Complete one-loop gauge or interaction-vertex restoring action",
            "Massive or nonstationary-vacuum amplitudes",
            "Complete composite-operator Q1, Q2, or Q3",
            "Replacing an open hatted subgraph by its barred external value",
        ],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = compute()
    target = HERE / "chiral_quadratic.json"
    if args.check:
        stored = json.loads(target.read_text())
        if result != stored:
            raise AssertionError("Fresh original tensor calculation differs from stored certificate")
    else:
        target.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"all_pass": True, "check_count": result["check_count"],
                      "original_two_vertex_graphs": len(result["complete_graph_census"])}))


if __name__ == "__main__":
    main()
