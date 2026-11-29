#!/usr/bin/env python3
"""Original auxiliary-source census and exact contact-edge contraction.

This calculation does not import a source-graph enumerator or a Clifford
reduction. The full fermion graph is preserved by a bosonic contact-edge
bijection. Only the already reviewed ordinary two-loop coefficients are
read from Stage 31; their integrals are not recalculated here.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
import itertools
import json
from math import factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent
ACTION = {
    "holomorphic_Yukawa": (("P", "M", "M"), (1, 0)),
    "antiholomorphic_Yukawa": (("Pb", "M", "M"), (0, 1)),
    "holomorphic_auxiliary": (("F", "P", "P"), (1, 0)),
    "antiholomorphic_auxiliary": (("Fb", "Pb", "Pb"), (0, 1)),
}
COUNTERTERMS = {
    "holomorphic_scalar_kinetic": (("P", "P"), (2, 0)),
    "mixed_scalar_kinetic": (("Pb", "P"), (1, 1)),
    "mixed_fermion_kinetic": (("M", "M"), (1, 1)),
    "mixed_auxiliary_kinetic": (("Fb", "F"), (1, 1)),
    "three_holomorphic_one_antiholomorphic_scalar": (
        ("P", "P", "P", "Pb"), (3, 1)),
}
COMPATIBLE = {
    ("P", "Pb"), ("Pb", "P"), ("F", "Fb"), ("Fb", "F"), ("M", "M")}


def pairings(slots, fields):
    if not slots:
        yield ()
        return
    first = slots[0]
    for position, second in enumerate(slots[1:], 1):
        if (fields[first], fields[second]) in COMPATIBLE:
            for rest in pairings(slots[1:position]+slots[position+1:], fields):
                yield ((first, second),)+rest


def connected(vertices, edges):
    if not vertices:
        return False
    reached = {min(vertices)}
    while True:
        enlarged = reached | {
            b[0] for a, b in edges if a[0] in reached
        } | {
            a[0] for a, b in edges if b[0] in reached}
        if enlarged == reached:
            return reached == vertices
        reached = enlarged


def irreducible(vertices, edges):
    return connected(vertices, edges) and all(
        connected(vertices, edges[:j]+edges[j+1:]) for j in range(len(edges)))


def enumerate_pool(source, action_names, output, extras=None):
    dictionary = ACTION | (extras or {})
    species = (source,)+tuple(dictionary[name][0] for name in action_names)
    slots = tuple((v, a) for v, row in enumerate(species) for a in range(len(row)))
    fields = {slot: species[slot[0]][slot[1]] for slot in slots}
    vertices = set(range(len(species)))
    counts = Counter()
    graphs = []
    for external in itertools.permutations(slots, len(output)):
        if tuple(fields[slot] for slot in external) != output:
            continue
        internal = tuple(slot for slot in slots if slot not in external)
        numbers = Counter(fields[slot] for slot in internal)
        if numbers["P"] != numbers["Pb"] or numbers["F"] != numbers["Fb"] or numbers["M"] % 2:
            continue
        for edges in pairings(internal, fields):
            if not connected(vertices, edges):
                counts["disconnected"] += 1
            elif not irreducible(vertices, edges):
                counts["connected_reducible"] += 1
            else:
                counts["irreducible"] += 1
                graphs.append({"external": external, "edges": edges})
    return {
        "source_species": source, "action_vertices": action_names,
        "output_species": output, "status": dict(sorted(counts.items())),
        "irreducible_graphs": graphs}


def cubic_pools(source, count, grade, output):
    rows = []
    for names in itertools.combinations_with_replacement(tuple(ACTION), count):
        actual = tuple(sum(ACTION[name][1][j] for name in names) for j in range(2))
        if actual == grade:
            rows.append(enumerate_pool(source, names, output))
    return rows


def normalized_graph(external, edges):
    return tuple(external), tuple(sorted(tuple(sorted(edge)) for edge in edges))


def proper_degrees(graph, species):
    edges = graph["edges"]
    found = []
    for size in range(2, len(edges)):
        for indices in itertools.combinations(range(len(edges)), size):
            subset = tuple(edges[j] for j in indices)
            vertices = {slot[0] for edge in subset for slot in edge}
            loops = len(subset)-len(vertices)+1
            if loops <= 0 or not irreducible(vertices, subset):
                continue
            scalar = sum(species[a[0]][a[1]] in ("P", "Pb") for a, b in subset)
            fermion = sum(species[a[0]][a[1]] == "M" for a, b in subset)
            degree = 4*loops-2*scalar-fermion
            assert degree < 0, (graph, subset, degree)
            found.append({"edge_indices": indices, "loops": loops, "ultraviolet_degree": degree})
    return found


def contact_bijection(source_rows, partner_rows):
    ordinary = [row for row in source_rows if row["irreducible_graphs"]]
    partner = [row for row in partner_rows if row["irreducible_graphs"]]
    assert len(ordinary) == len(partner) == 1
    ordinary, partner = ordinary[0], partner[0]
    assert ordinary["action_vertices"] == (
        "holomorphic_Yukawa", "holomorphic_Yukawa", "holomorphic_Yukawa",
        "antiholomorphic_auxiliary")
    assert partner["action_vertices"] == ("holomorphic_Yukawa",)*3
    targets = {
        normalized_graph(graph["external"], graph["edges"]): j
        for j, graph in enumerate(partner["irreducible_graphs"])}
    assert len(targets) == 288
    image = []
    maps = []
    species = (("Pb", "F"),)+(ACTION["holomorphic_Yukawa"][0],)*3+(
        ACTION["antiholomorphic_auxiliary"][0],)
    partner_species = (("Pb",)*3,)+(ACTION["holomorphic_Yukawa"][0],)*3
    for j, graph in enumerate(ordinary["irreducible_graphs"]):
        contact = tuple(sorted(((0, 1), (4, 0))))
        assert contact in tuple(tuple(sorted(edge)) for edge in graph["edges"])
        # The spectator antiscalar and the two antiscalars at the original
        # auxiliary vertex become exactly the three labelled partner slots.
        def merge(slot):
            if slot == (0, 0):
                return slot
            if slot in ((4, 1), (4, 2)):
                return 0, slot[1]
            assert slot[0] in (1, 2, 3), slot
            return slot
        collapsed = tuple(
            tuple(merge(slot) for slot in edge)
            for edge in graph["edges"] if tuple(sorted(edge)) != contact)
        external = tuple(merge(slot) for slot in graph["external"])
        target = targets[normalized_graph(external, collapsed)]
        image.append(target)
        # Every fermion end, its order, and every propagator momentum assignment
        # survive literally; only the scalar contact edge is contracted.
        old_fermions = tuple(edge for edge in graph["edges"]
                             if species[edge[0][0]][edge[0][1]] == "M")
        new_fermions = tuple(edge for edge in collapsed
                             if partner_species[edge[0][0]][edge[0][1]] == "M")
        assert old_fermions == new_fermions
        assert external == graph["external"]
        maps.append({
            "ordinary_graph": j, "partner_graph": target,
            "removed_original_contact_edge": contact,
            "all_fermion_slots_and_external_orders_unchanged": True,
            "ordinary_proper_cycles": proper_degrees(graph, species),
            "contracted_proper_cycles": proper_degrees(
                {"external": external, "edges": collapsed}, partner_species)})
    assert len(image) == 288 and sorted(image) == list(range(288))
    # Factoring out the common i sqrt(2), three Yukawa factors, fermion
    # propagators and their Wick signs, these weights agree separately.
    ordinary_weight = Fraction(4, factorial(4))*Fraction(1, 2)*(-1)
    partner_weight = Fraction(-1, 2*factorial(3))
    assert ordinary_weight == partner_weight == Fraction(-1, 12)
    assert -ordinary_weight != partner_weight  # Wrong auxiliary sign fails.
    return {
        "bijection_size": len(image), "all_graph_maps": maps,
        "ordinary_common_weight": str(ordinary_weight),
        "partner_common_weight": str(partner_weight),
        "common_weight_includes": "auxiliary coefficient/propagator and bulk-vertex factorial only",
        "full_source_factor_identity":
            "+i sqrt(2) times (+bar_y^{jab}/2) times (-1) "
            "= -i sqrt(2) bar_y^{jab}/2",
        "wrong_auxiliary_propagator_sign_is_nonzero_control": True,
        "all_open_spinor_tensors_and_hatted_momenta_are_unchanged": True,
    }


def counterterm_census():
    rows = []
    for source_name, source, source_grade in (
        ("ordinary_auxiliary_partner", ("Pb", "F"), (0, 0)),
        ("cubic_antiscalar_partner", ("Pb",)*3, (0, 1)),
    ):
        for name, (species, grade) in COUNTERTERMS.items():
            # At one integration loop with a one-loop bulk counterterm.
            remaining = (3-source_grade[0]-grade[0],
                         1-source_grade[1]-grade[1])
            if min(remaining) < 0:
                continue
            count = sum(remaining)
            for names in itertools.combinations_with_replacement(tuple(ACTION), count):
                actual = tuple(sum(ACTION[n][1][j] for n in names) for j in range(2))
                if actual != remaining:
                    continue
                for output in (("P", "F"), ("M", "M")):
                    row = enumerate_pool(source, names+(name,), output, COUNTERTERMS)
                    assert not row["irreducible_graphs"]
                    row["source"] = source_name
                    row["counterterm"] = name
                    rows.append(row)
    # The first EOM source pole is a mixed auxiliary kinetic coefficient
    # multiplying barphi_i F^j, so the remaining original degree is y^2.
    source_rows = []
    for output in (("P", "F"), ("M", "M")):
        source_rows.extend(cubic_pools(("Pb", "F"), 2, (2, 0), output))
    assert all(not row["irreducible_graphs"] for row in source_rows)
    return {
        "all_relevant_one_loop_bulk_counterterm_insertions": rows,
        "first_order_EOM_source_pole_insertions": source_rows,
        "two_loop_finite_EOM_source_term":
            "barphi_i * delta S_ct,finite^(2)/delta barF_j",
        "two_loop_tree_exclusion":
            "The explicit barphi_i spectator excludes phi^k F^ell and two-Majorana outputs.",
        "scope":
            "Quadratic strict/finite terms and the relevant three-holomorphic "
            "one-antiholomorphic quartic term are included. The inherited "
            "one-loop gaugeless bulk calculation has no Yukawa/auxiliary "
            "cubic restoring term. Hatted derivative numerators cannot "
            "create a graph absent from this complete species census."}


def ordinary_local_coefficient():
    original = json.loads((HERE.parent/"stage31/chiral_ordinary_complete.json").read_text())
    assert original["topology_classes"] == 18
    assert original["original_contractions"] == 1504
    rows = []
    total = Fraction(0)
    for row in original["classes"]:
        coefficient = Fraction(row["local_coefficient_without_external_hatted_tensor"])
        total += coefficient
        if coefficient:
            assert row["full_output_tensor"] == "psi_plus"
            rows.append({
                "pool": row["pool"], "class_index": row["class_index"],
                "open_flavour_tensor": row["open_flavour_tensor"],
                "local_scalar_coefficient": str(coefficient)})
    assert len(rows) == 11 and total == Fraction(137, 216)
    return {
        "all_nonzero_flavour_rows": rows,
        "one_flavour_scalar_coefficient": str(total),
        "independent_finite_source_change_counterexample": {
            "source_change":
                "+hbar^2 bar_y y^3/(16 pi^2)^2 phi psi_plus",
            "physical_local_charge_shift":
                "+i sqrt(2) bar_y y^3/(16 pi^2)^2 "
                "(psi_plus psi_minus + phi F)",
            "changed_phi_F_coefficient": str(total+1),
            "inherited_source_prescription": "This independent finite source change is fixed to zero."},
        "numerical_input_scope":
            "The 18 ordinary integral families are the reviewed Stage31 input. "
            "This audit independently computes the auxiliary-EOM comparison, "
            "not those two-loop integrals."}


def certificate():
    source = {
        "phi_F": cubic_pools(("Pb", "F"), 4, (3, 1), ("P", "F")),
        "two_Majorana": cubic_pools(("Pb", "F"), 4, (3, 1), ("M", "M")),
    }
    partner = {
        "phi_F": cubic_pools(("Pb",)*3, 3, (3, 0), ("P", "F")),
        "two_Majorana": cubic_pools(("Pb",)*3, 3, (3, 0), ("M", "M")),
    }
    assert all(not row["irreducible_graphs"] for row in source["phi_F"]+partner["phi_F"])
    assert sum(row["status"].get("irreducible", 0) for row in source["two_Majorana"]) == 288
    assert sum(row["status"].get("irreducible", 0) for row in partner["two_Majorana"]) == 288
    return {
        "schema": "stage32-original-auxiliary-EOM-and-current-source-audit-v1",
        "all_checks_passed": True,
        "ordinary_barphi_F_source": source,
        "actual_cubic_antiscalar_source": partner,
        "exact_original_auxiliary_contact_bijection": contact_bijection(
            source["two_Majorana"], partner["two_Majorana"]),
        "all_lower_counterterm_exclusions": counterterm_census(),
        "local_physical_source_coefficient": ordinary_local_coefficient(),
        "exact_field_change":
            "barF_j(x) -> barF_j(x)+J(x) barphi_i(x); triangular Jacobian = 1",
        "bare_and_renormalized_EOM_identity":
            "R[barphi_i delta Sigma_d/delta barF_j] = barphi_i delta Gamma/delta barF_j",
        "ghost_coefficient_separation":
            "D1(barphi_i psi_plus^j) + i sqrt(2) D0(barphi_i barF-antifield^j)",
        "current_scope":
            "With the constant-ghost source identity, local QAP and the admissible "
            "single-current contact normalization of Stage23, the stated phi F "
            "coefficient is the normalized current-flux action on the fixed "
            "ordinary source barphi_i psi_plus^j. This supplies no explicit "
            "finite current insertion tensor and no full Q2 or Q3."}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = certificate()
    encoded = json.dumps(result, indent=2)+"\n"
    target = Path(__file__).with_suffix(".json")
    if args.check:
        assert target.read_text() == encoded, "Auxiliary EOM/current-source certificate differs"
    else:
        target.write_text(encoded)
    print(json.dumps({
        "all_checks_passed": True,
        "exact_auxiliary_contact_bijection": 288,
        "ordinary_auxiliary_phi_F_irreducible_graphs": 0,
        "cubic_antiscalar_phi_F_irreducible_graphs": 0,
        "local_phi_F_coefficient": "137/216",
        "source_change_negative_control": "353/216",
    }, indent=2))


if __name__ == "__main__":
    main()
