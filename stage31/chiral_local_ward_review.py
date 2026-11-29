#!/usr/bin/env python3
"""Independent species and local-tensor audit of the chiral bilinear Ward block.

No source-census or graph engine is imported. This proves the exclusions
needed for the complete local phi F coefficient and the calculated
ordinary/partner/lower two-Majorana contribution. A possible finite
two-loop antifield correction to the latter remains explicit.
"""
from __future__ import annotations

import argparse
from collections import Counter
import itertools
import json
from pathlib import Path

import sympy as s

HERE = Path(__file__).resolve().parent
epsilon = s.Symbol("epsilon")
ACTION = {
    "holomorphic_Yukawa": ("P", "M", "M"),
    "antiholomorphic_Yukawa": ("Pb", "M", "M"),
    "holomorphic_auxiliary": ("F", "P", "P"),
    "antiholomorphic_auxiliary": ("Fb", "Pb", "Pb"),
}


def compatible(first, second):
    return (first, second) in {
        ("P", "Pb"), ("Pb", "P"), ("F", "Fb"), ("Fb", "F"), ("M", "M")}


def matchings(slots, fields):
    if not slots:
        yield ()
        return
    first = slots[0]
    for position in range(1, len(slots)):
        second = slots[position]
        if compatible(fields[first], fields[second]):
            remainder = slots[1:position]+slots[position+1:]
            for tail in matchings(remainder, fields):
                yield ((first, second),)+tail


def connected(vertex_count, edges):
    reached = {0}
    while True:
        next_reached = reached | {
            second[0] for first, second in edges if first[0] in reached
        } | {
            first[0] for first, second in edges if second[0] in reached}
        if next_reached == reached:
            return len(reached) == vertex_count
        reached = next_reached


def pool(source_species, action_names, output):
    species = (source_species,)+tuple(ACTION[name] for name in action_names)
    slots = tuple((vertex, position) for vertex, row in enumerate(species)
                  for position in range(len(row)))
    fields = {slot: species[slot[0]][slot[1]] for slot in slots}
    status = Counter()
    irreducible = []
    for outside in itertools.permutations(slots, len(output)):
        if tuple(fields[slot] for slot in outside) != output:
            continue
        internal = tuple(slot for slot in slots if slot not in outside)
        counts = Counter(fields[slot] for slot in internal)
        if counts["P"] != counts["Pb"] or counts["F"] != counts["Fb"] or counts["M"] % 2:
            continue
        for edges in matchings(internal, fields):
            if not connected(len(species), edges):
                status["disconnected"] += 1
            elif any(not connected(len(species), edges[:index]+edges[index+1:])
                     for index in range(len(edges))):
                status["connected_reducible"] += 1
            else:
                status["irreducible"] += 1
                irreducible.append({"external_slots": outside, "edges": edges})
    return {
        "action_vertices": action_names, "source_species": source_species,
        "output_species": output, "status": dict(sorted(status.items())),
        "irreducible_matchings": irreducible}


def selected_pools(source_species, count, grade, output):
    result = []
    for names in itertools.combinations_with_replacement(tuple(ACTION), count):
        actual = (sum(name.startswith("holomorphic") for name in names),
                  sum(name.startswith("antiholomorphic") for name in names))
        if actual != grade:
            continue
        result.append(pool(source_species, names, output))
    return result


def independent_census():
    partner = {
        "P_F": selected_pools(("Pb", "Pb", "Pb"), 3, (3, 0), ("P", "F")),
        "M_M": selected_pools(("Pb", "Pb", "Pb"), 3, (3, 0), ("M", "M")),
    }
    assert sum(row["status"].get("irreducible", 0) for row in partner["P_F"]) == 0
    assert sum(row["status"].get("connected_reducible", 0) for row in partner["P_F"]) == 60
    assert sum(row["status"].get("disconnected", 0) for row in partner["P_F"]) == 12
    assert sum(row["status"].get("irreducible", 0) for row in partner["M_M"]) == 288
    lower = {}
    for name, species, grade in (
        ("calculated_phi_F", ("P", "F"), (1, 1)),
        ("calculated_psi_plus_psi_minus", ("M", "M"), (1, 1)),
        ("calculated_barphi_F", ("Pb", "F"), (2, 0)),
        ("retained_one_field_evanescent_antiscalar", ("Pb",), (2, 1)),
    ):
        vertices = 3 if len(species) == 1 else 2
        lower[name] = {
            "P_F": selected_pools(species, vertices, grade, ("P", "F")),
            "M_M": selected_pools(species, vertices, grade, ("M", "M")),
        }
        assert sum(row["status"].get("irreducible", 0)
                   for row in lower[name]["P_F"]) == 0
        expected = 16 if name == "calculated_psi_plus_psi_minus" else 0
        assert sum(row["status"].get("irreducible", 0)
                   for row in lower[name]["M_M"]) == expected
    nonzero = [row for row in lower["calculated_psi_plus_psi_minus"]["M_M"]
               if row["irreducible_matchings"]]
    assert len(nonzero) == 1
    assert nonzero[0]["action_vertices"] == ("holomorphic_Yukawa", "antiholomorphic_Yukawa")
    for graph in nonzero[0]["irreducible_matchings"]:
        outside = graph["external_slots"]
        edges = graph["edges"]
        assert {slot[0] for slot in outside} == {1, 2}
        assert len(edges) == 3
        assert {frozenset((first[0], second[0])) for first, second in edges} == {
            frozenset((0, 1)), frozenset((0, 2)), frozenset((1, 2))}
        assert {first[1] if first[0] == 0 else second[1]
                for first, second in edges if 0 in (first[0], second[0])} == {0, 1}
    return {"actual_partner": partner, "composed_local_lower_sources": lower,
            "all_phi_F_irreducible_counts": 0,
            "only_nonzero_lower_two_Majorana_count": 16,
            "one_field_evanescent_source_retained": True}


def lower_mixed_tensor():
    # At output momenta 0,p, the source's two fermion lines carry
    # k and k+p; the remaining scalar carries k. The mixed metric is zero.
    # Feynman means -x p and (1-x)p supply -x(1-x) hat(p)_M bar(p)_N.
    coefficient = (
        -s.gamma(1+epsilon)*s.gamma(1-epsilon)*s.gamma(2-epsilon)
        / s.gamma(3-2*epsilon))
    exact = -s.gamma(1+epsilon)*s.gamma(1-epsilon)**2 / (
        2*(1-2*epsilon)*s.gamma(1-2*epsilon))
    assert s.simplify(s.expand_func(coefficient/exact)) == 1
    assert s.limit(exact, epsilon, 0) == -s.Rational(1, 2)
    # The chiral factor on each source leg is retained. An attachment to
    # the holomorphic vertex keeps its hatted slash, while the attachment
    # to the antiholomorphic vertex keeps its barred slash.
    return {
        "two_complete_row_orders": [
            "hatted source-plus chain tensor barred source-minus chain",
            "barred source-plus chain tensor hatted source-minus chain"],
        "denominator": "(k^2)^2 (k+p)^2",
        "mixed_numerator": "hat(k)_M bar(k+p)_mu or bar(k)_mu hat(k+p)_M",
        "mixed_metric": "g_hat_bar=0",
        "full_tensor":
            "hat(p)_M bar(p)_mu / p^2 times the displayed scalar coefficient "
            "times exp(gamma_E epsilon)(mu^2/p^2)^epsilon/(16 pi^2)",
        "all_epsilon_scalar_coefficient": str(exact),
        "finite_scalar_coefficient": "-1/2",
        "local_coefficient_with_no_external_hatted_momentum": "0",
        "output_scope":
            "Both original Majorana output rows remain open. No source-state closure "
            "or replacement of the complete tensor by a scalar zero is used.",
    }


def local_ordinary_inputs():
    published = json.loads((HERE/"chiral_ordinary_complete.json").read_text())
    assert published["topology_classes"] == 18
    assert published["original_contractions"] == 1504
    assert published["distinct_flavour_tensors"] == 17
    records = []
    total = s.Integer(0)
    counterterm = s.Integer(0)
    for row in published["classes"]:
        coefficient = s.sympify(row["local_coefficient_without_external_hatted_tensor"])
        assert coefficient.is_Rational
        if row["full_output_tensor"] != "psi_plus":
            assert coefficient == 0
        total += coefficient
        counterterm += s.Rational(row["overall_strict_source_counterterm_residue"])
        records.append({
            "pool": row["pool"], "class_index": row["class_index"],
            "original_open_flavour_tensor": row["open_flavour_tensor"],
            "ordinary_local_coefficient": str(coefficient),
            "phi_F_source_Ward_coefficient_in_units_i_sqrt2_over_16pi2_squared": str(coefficient),
        })
    assert total == s.Rational(137, 216)
    assert counterterm == s.Rational(25, 36)
    return {
        "all_original_local_flavour_rows": records,
        "one_chiral_multiplet_phi_F_coefficient":
            "137 i sqrt(2) bar_y y^3/[216 (16 pi^2)^2] phi F",
        "one_chiral_multiplet_source_counterterm_residue": str(counterterm),
        "ordinary_integral_independence_limit":
            "The complete ordinary coefficients are imported from their separately "
            "evaluated and reviewed calculation packets, not recalculated here."}


def bilinear_variation():
    ordinary_forward, ordinary_reverse, partner = s.symbols(
        "ordinary_forward ordinary_reverse actual_partner")
    plus = s.Matrix(4, 1, s.symbols("plus0:4"))
    minus = s.Matrix(4, 1, s.symbols("minus0:4"))
    charge = s.zeros(4)
    index = 0
    entries = s.symbols("charge0:6")
    for a in range(4):
        for b in range(a+1, 4):
            charge[a, b] = entries[index]
            charge[b, a] = -entries[index]
            index += 1
    vertex = ordinary_reverse*plus*minus.T-ordinary_forward*minus*plus.T-partner*charge
    exchanged = ordinary_forward*plus*minus.T-ordinary_reverse*minus*plus.T-partner*charge
    assert s.expand(vertex+exchanged.T) == s.zeros(4)
    return {
        "ordinary_vertex_rule":
            "For each scalar coefficient multiplying flavour(k,ell), its contribution "
            "is +coefficient*flavour(ell,k)*s_plus^T s_minus "
            "-coefficient*flavour(k,ell)*s_minus^T s_plus.",
        "actual_partner_rule":
            "Subtract its three complete charge-tensor flavour classes, each with "
            "local vertex coefficient (1/4) C_d(1+gamma5)/2.",
        "one_chiral_multiplet_calculated_local_vertex":
            "i sqrt(2) bar_y y^3/(16 pi^2)^2 "
            "{(137/216)(s_plus^T s_minus-s_minus^T s_plus) "
            "-(3/4) C_d(1+gamma5)/2}",
        "Majorana_density_factor": "1/2",
        "both_output_spinor_indices": "open",
        "remaining_two_Majorana_term":
            "(Gamma^(2)_finite,barphi_i) psi_plus^j in the selected rigid-ghost "
            "and two-Majorana channel. Original 1PI antifield loops vanish, but "
            "this alone does not fix a possible finite restoring antifield counterterm.",
        "conditional_completion":
            "The displayed two-Majorana vertex is complete only if the additional "
            "classical-linear-antifield normalization is imposed and shown compatible "
            "with the required two-loop bulk restoration.",
        "explicit_finite_canonical_ambiguity":
            "At order hbar^2 the generator bar_y y^3/(16 pi^2)^2 "
            "integral barphi-antifield*phi induces a barphi-antifield*Q0phi term "
            "and its canonical completion. Since Q0phi=-i sqrt(2)psi_minus, "
            "the fixed-source two-Majorana output changes, while phi F remains "
            "protected. Zero independent homogeneous finite changes forbids an "
            "arbitrary extra mixing but does not calculate the particular "
            "required two-loop restoring solution.",
        "full_finite_routing_qualification":
            "Only the local coefficients are used in this global statement. "
            "General finite two-fermion kernels require both scalar/fermion momentum "
            "assignments of every ordinary flavour. Only the stated primitive exchange "
            "has been additionally evaluated."}


def certificate():
    return {
        "schema": "stage31-independent-local-chiral-bilinear-ward-review-v1",
        "independent_original_species_census": independent_census(),
        "complete_lower_mixed_tensor": lower_mixed_tensor(),
        "complete_local_ordinary_input": local_ordinary_inputs(),
        "local_two_Majorana_rule": bilinear_variation(),
        "bulk_bracket_exclusions": {
            "Gamma2_O":
                "Differentiation with respect to the explicit source barF-antifield "
                "leaves the original spectator barphi_i and cannot yield phi F. "
                "A possible finite antifield term acting on barphi_i has, by "
                "renormalizable dimension and Grassmann parity, a one-fermion output; "
                "multiplication by the source psi_plus^j gives two fermions, not phi F. "
                "Therefore phi F is protected even without fixing this finite "
                "two-loop antifield sector. Its possible two-Majorana contribution "
                "is explicitly retained.",
            "Gamma1_R1O":
                "R1O has no antifield output: the source barF-antifield piece and every "
                "original gaugeless supersymmetry-antifield vertex have one dynamical leg. "
                "Any loop connected to such a vertex has a bridge, hence no 1PI correction. "
                "The inherited finite bulk restoration contains no antifields.",
            "finite_bulk_insertions":
                "The ordinary table already includes all prescribed scalar kinetic "
                "restoring insertions. A quadratic insertion by itself cannot make a "
                "1PI correction to a bilinear lower source. No extra homogeneous finite "
                "source or partner term is introduced.",
        },
        "scope":
            "Complete local phi F source-Ward coefficient and the calculated local "
            "ordinary/partner/lower two-Majorana contribution for "
            "barphi_i(psi_plus^j+i sqrt(2)barF-antifield^j), g=0, zero masses, "
            "coupling y^3 bar_y, with no explicit external hatted-momentum tensor. "
            "The full continued ordinary amplitudes and partner matrices are retained "
            "separately. A possible finite two-loop antifield term is not fixed by "
            "the absence of original 1PI antifield loops; it remains in the "
            "two-Majorana Ward block. No complete two-Majorana Ward operation, "
            "full source operation in every output/momentum channel, or "
            "physical-current identification of Q2/Q3 is asserted.",
        "independence":
            "The species matcher and connectivity/irreducibility census are implemented "
            "here without importing any original graph or source-census module. "
            "The mixed tensor integral follows a separate direct Feynman beta integral.",
        "all_checks_pass": True,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = certificate()
    encoded = json.dumps(result, indent=2, sort_keys=True)+"\n"
    target = Path(__file__).with_suffix(".json")
    if args.check:
        assert target.read_text() == encoded, "Local chiral Ward review changed"
    else:
        target.write_text(encoded)
    print(json.dumps({
        "all_checks_pass": True, "partner_phi_F_irreducible": 0,
        "lower_phi_F_irreducible": 0, "partner_two_Majorana_irreducible": 288,
        "lower_two_Majorana_irreducible": 16,
        "lower_two_Majorana_local_hat_free": 0,
        "one_multiplet_local_phi_F_rational_coefficient": "137/216",
    }), flush=True)


if __name__ == "__main__":
    main()
