#!/usr/bin/env python3
"""Original two-loop chiral source graph census and evaluated subfamilies.

All original scalar, auxiliary, and Majorana slots remain labelled.
The census does not identify a candidate ultraviolet subgraph with a
nonzero counterterm before its full tensor has been calculated.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import gzip
import itertools
import json
from math import factorial
from pathlib import Path
import sys

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage29"))
import nested_forests as NESTED
import chiral_quadratic as QUADRATIC
import chiral_source_yukawa as ORIGINAL
import chiral_source_mixed as OPEN
from chiral_open_selfenergy import hats

ACTION = {
    "holomorphic_Yukawa": ("P", "M", "M"),
    "antiholomorphic_Yukawa": ("Pb", "M", "M"),
    "holomorphic_auxiliary": ("F", "P", "P"),
    "antiholomorphic_auxiliary": ("Fb", "Pb", "Pb"),
}
BREAKING = {
    "holomorphic_three_fermion_breaking": (("M", "M", "M"), None),
    "holomorphic_scalar_derivative_breaking": (("P", "Pb", "M"), 1),
    "antiholomorphic_scalar_derivative_breaking": (("Pb", "Pb", "M"), 1),
}


def compatible(first, second):
    return (first, second) in (("P", "Pb"), ("Pb", "P"), ("F", "Fb"), ("Fb", "F"), ("M", "M"))


def pairings(slots, fields):
    if not slots:
        yield ()
        return
    first, *rest = slots
    for index, second in enumerate(rest):
        if compatible(fields[first], fields[second]):
            for tail in pairings(rest[:index]+rest[index+1:], fields):
                yield ((first, second),)+tail


def connected(vertices, lines):
    if not vertices:
        return False
    reached = {next(iter(vertices))}
    while True:
        expanded = reached | {b[0] for a, b in lines if a[0] in reached} | {a[0] for a, b in lines if b[0] in reached}
        if expanded == reached:
            return reached == set(vertices)
        reached = expanded


def irreducible(vertices, lines):
    return connected(vertices, lines) and all(connected(vertices, lines[:index]+lines[index+1:])
                                             for index in range(len(lines)))


def line_kind(field):
    return "fermion" if field == "M" else "auxiliary" if field in ("F", "Fb") else "scalar"


def tensor_flavour(names, species, external, lines, source_partner=False):
    slots = [(v, slot) for v, fields in enumerate(species) for slot in range(len(fields))]
    parent = {slot: slot for slot in slots}
    def find(slot):
        while parent[slot] != slot:
            slot = parent[slot]
        return slot
    for first, second in lines:
        parent[find(first)] = find(second)
    fixed = {find((0, 0)): "i"}
    if not source_partner:
        fixed[find((0, 1))] = "j"
    fixed[find(external[0])] = "k"
    fixed[find(external[1])] = "ell"
    roots = {find(slot) for slot in slots}
    dummy = sorted(roots-set(fixed))
    candidates = []
    for ordering in itertools.permutations(dummy):
        assignment = dict(fixed)
        assignment.update({root: f"internal{index}" for index, root in enumerate(ordering)})
        factors = []
        if source_partner:
            factors.append(("bar_y", "j", assignment[find((0, 1))], assignment[find((0, 2))]))
        for vertex, name in enumerate(names[1:], 1):
            factor = "bar_y" if name.startswith("antiholomorphic") else "y"
            factors.append((factor,)+tuple(sorted(assignment[find((vertex, slot))]
                                                for slot in range(len(species[vertex])))))
        candidates.append(tuple(sorted(factors)))
    return min(candidates)


def graph_key(names, species, external, lines):
    groups = defaultdict(list)
    for vertex, name in enumerate(names):
        groups[name].append(vertex)
    choices = [list(itertools.permutations(group)) for group in groups.values()]
    candidates = []
    for selections in itertools.product(*choices):
        rename = {old: new for group, selected in zip(groups.values(), selections) for old, new in zip(group, selected)}
        edges = tuple(sorted((min(rename[a[0]], rename[b[0]]), max(rename[a[0]], rename[b[0]]),
                              line_kind(species[a[0]][a[1]])) for a, b in lines))
        outputs = tuple((rename[v], species[v][slot]) for v, slot in external)
        candidates.append((edges, outputs))
    return min(candidates)


def proper_candidates(names, species, external, lines, derivative_slot=None):
    answer = []
    for size in range(1, len(lines)):
        for chosen in itertools.combinations(range(len(lines)), size):
            selected = tuple(lines[index] for index in chosen)
            vertices = {vertex for edge in selected for vertex, slot in edge}
            loops = len(selected)-len(vertices)+1
            if loops <= 0 or not irreducible(vertices, selected):
                continue
            degree = 4*loops-sum({"scalar": 2, "fermion": 1, "auxiliary": 0}[line_kind(species[a[0]][a[1]])]
                                 for a, b in selected)
            used = {slot for edge in selected for slot in edge}
            if derivative_slot in used:
                degree += 1
            if degree < 0:
                continue
            boundary = [(v, slot) for v in vertices for slot in range(len(species[v])) if (v, slot) not in used]
            has_source = 0 in vertices
            has_breaking = any("breaking" in names[v] for v in vertices)
            role = ("joint_source_breaking" if has_source and has_breaking else "source" if has_source
                    else "action_breaking" if has_breaking else "bulk")
            auxiliary_tadpole = (len(selected) == 2
                                 and sorted(line_kind(species[a[0]][a[1]]) for a, b in selected) == ["auxiliary", "scalar"]
                                 and not has_breaking)
            answer.append({"edge_indices": list(chosen), "loops": loops,
                           "superficial_degree": degree, "role": role,
                           "original_vertices": sorted(names[v] for v in vertices),
                           "external_species": sorted(species[v][slot] for v, slot in boundary),
                           "original_scaleless_auxiliary_scalar_tadpole": auxiliary_tadpole})
    return answer


def enumerate_pool(names, species, output, derivative_slot=None, source_partner=False):
    slots = [(v, slot) for v, fields in enumerate(species) for slot in range(len(fields))]
    fields = {slot: species[slot[0]][slot[1]] for slot in slots}
    status = Counter()
    representatives = {}
    for external in itertools.permutations(slots, len(output)):
        if tuple(fields[slot] for slot in external) != output:
            continue
        internal = [slot for slot in slots if slot not in external]
        counts = Counter(fields[slot] for slot in internal)
        if counts["P"] != counts["Pb"] or counts["F"] != counts["Fb"] or counts["M"] % 2:
            continue
        for lines in pairings(internal, fields):
            vertices = set(range(len(species)))
            if not connected(vertices, lines):
                status["disconnected"] += 1
                continue
            if not irreducible(vertices, lines):
                status["connected_one_particle_reducible"] += 1
                continue
            status["one_particle_irreducible"] += 1
            key = graph_key(names, species, external, lines)
            flavour = tensor_flavour(names, species, external, lines, source_partner)
            identifier = repr((key, flavour))
            if identifier not in representatives:
                proper = proper_candidates(names, species, external, lines, derivative_slot)
                representatives[identifier] = {
                    "canonical_original_graph": {"edges": key[0], "external_vertices_and_species": key[1]},
                    "open_flavour_tensor": flavour,
                    "original_slot_pairing": lines, "original_external_slots": external,
                    "proper_ultraviolet_candidates": proper,
                    "contains_original_scaleless_auxiliary_scalar_subloop": any(
                        row["original_scaleless_auxiliary_scalar_tadpole"] for row in proper),
                    "labelled_matchings": 0, "Majorana_Wick_signs": Counter(),
                }
            fermion_order = [slots.index(slot) for edge in lines for slot in edge if fields[slot] == "M"]
            fermion_order += [slots.index(slot) for slot in external if fields[slot] == "M"]
            sign = (-1)**sum(first > second for index, first in enumerate(fermion_order)
                             for second in fermion_order[index+1:])
            record = representatives[identifier]
            record["labelled_matchings"] += 1
            record["Majorana_Wick_signs"][str(sign)] += 1
    return {"original_vertex_names": names, "original_slot_species": species,
            "external_species": output, "status_counts": dict(sorted(status.items())),
            "topology_and_open_flavour_classes": [representatives[key] for key in sorted(representatives)]}


def total_grade(names):
    return (sum(name.startswith("holomorphic") for name in names),
            sum(name.startswith("antiholomorphic") for name in names))


def census():
    ordinary = []
    for pool in itertools.combinations_with_replacement(ACTION, 4):
        names = ("ordinary_source",)+pool
        result = enumerate_pool(names, (("Pb", "M"),)+tuple(ACTION[name] for name in pool), ("P", "M"))
        if result["status_counts"]:
            ordinary.append(result)
    raw = {}
    for output in (("P", "F"), ("M", "M")):
        records = []
        for breaking, (fields, derivative) in BREAKING.items():
            for pool in itertools.combinations_with_replacement(ACTION, 3):
                names = ("ordinary_source", breaking)+pool
                result = enumerate_pool(names, (("Pb", "M"), fields)+tuple(ACTION[name] for name in pool),
                                        output, None if derivative is None else (1, derivative))
                if result["status_counts"]:
                    records.append(result)
        raw["_".join(output)] = records
    partner = {}
    for output in (("P", "F"), ("M", "M")):
        partner_rows = []
        for pool in itertools.combinations_with_replacement(ACTION, 3):
            names = ("original_three_antiscalar_partner",)+pool
            result = enumerate_pool(names, (("Pb", "Pb", "Pb"),)+tuple(ACTION[name] for name in pool),
                                    output, source_partner=True)
            if result["status_counts"]:
                partner_rows.append(result)
        partner["_".join(output)] = partner_rows
    lower = {}
    for source_name, species, required_grade in (
            ("calculated_phi_F", ("P", "F"), (1, 1)),
            ("calculated_psi_plus_psi_minus", ("M", "M"), (1, 1)),
            ("calculated_barphi_F", ("Pb", "F"), (2, 0))):
        lower[source_name] = {}
        for output in (("P", "F"), ("M", "M")):
            rows = []
            for pool in itertools.combinations_with_replacement(ACTION, 2):
                if total_grade(pool) != required_grade:
                    continue
                result = enumerate_pool((source_name,)+pool, (species,)+tuple(ACTION[name] for name in pool), output)
                if result["status_counts"]:
                    rows.append(result)
            lower[source_name]["_".join(output)] = rows
    return {"ordinary_two_loop_source": ordinary,
            "original_action_breaking_two_loop_families": raw,
            "actual_classical_partner_two_loop": partner,
            "ordinary_one_loop_lower_source_operation": lower}


def canonical_factors(factors):
    fixed = {"i", "j", "k", "ell"}
    dummy = sorted({x for factor in factors for x in factor[1:]}-fixed)
    values = []
    for permutation in itertools.permutations(dummy):
        rename = {old: f"internal{index}" for index, old in enumerate(permutation)}
        values.append(tuple(sorted((factor[0],)+tuple(sorted(rename.get(x, x) for x in factor[1:]))
                                   for factor in factors)))
    return min(values)


def selected_flavour():
    return canonical_factors((("y", "k", "j", "n"), ("y", "ell", "a", "n"),
                              ("y", "i", "r", "s"), ("bar_y", "a", "r", "s")))


def scalar_edge_matchings():
    names = ("ordinary_source", "holomorphic_Yukawa", "holomorphic_Yukawa",
             "holomorphic_Yukawa", "antiholomorphic_Yukawa")
    species = (("Pb", "M"),)+tuple(ACTION[name] for name in names[1:])
    slots = [(v, slot) for v, row in enumerate(species) for slot in range(len(row))]
    fields = {slot: species[slot[0]][slot[1]] for slot in slots}
    records = []
    for external in itertools.permutations(slots, 2):
        if tuple(fields[slot] for slot in external) != ("P", "M") or external[1][0] == 4:
            continue
        for lines in pairings([slot for slot in slots if slot not in external], fields):
            if not irreducible(set(range(5)), lines):
                continue
            inner_hol = [b[0] if a == (0, 0) else a[0] for a, b in lines if (0, 0) in (a, b)][0]
            bubble = [edge for edge in lines if {edge[0][0], edge[1][0]} == {inner_hol, 4}
                      and fields[edge[0]] == "M"]
            if len(bubble) != 2:
                continue
            order = [slots.index(slot) for edge in lines for slot in edge if fields[slot] == "M"]
            order += [slots.index(external[1])]
            sign = (-1)**sum(a > b for index, a in enumerate(order) for b in order[index+1:])
            records.append({"external": external, "lines": lines, "inner_hol": inner_hol,
                            "wick_sign": sign})
    return names, species, fields, records


def literal_scalar_edge_replay(hat_directions, state_number):
    generators = hats(hat_directions)
    size = generators[0].rows
    state = (sp.eye(size)[:, 0] if state_number == 0 else
             sp.Matrix([sp.Rational(3, 5), sp.Rational(4, 5)]+[0]*(size-2)))
    charge = sp.kronecker_product(ORIGINAL.CV.C4, sp.eye(size))
    left = sp.kronecker_product((sp.eye(4)+ORIGINAL.CV.G5)/2, sp.eye(size))
    right = sp.eye(charge.rows)-left
    gamma = [sp.kronecker_product(g, sp.eye(size)) for g in ORIGINAL.CV.GAMMA]
    gamma += [sp.kronecker_product(ORIGINAL.CV.G5, g) for g in generators]
    row = sp.kronecker_product(sp.eye(4)[0, :], state.T)
    k = sp.Matrix([1, 2, 3, 4]+[2+a for a in range(hat_directions)])
    p = sp.Matrix([2, -1, 1, 3]+[3-2*a for a in range(hat_directions)])
    ell = sp.Matrix([3, 1, -2, 2]+[1+a for a in range(hat_directions)])
    q = k+p
    names, species, fields, records = scalar_edge_matchings()
    total = sp.zeros(1, charge.rows)
    for record in records:
        external, lines, inner_hol = record["external"], record["lines"], record["inner_hol"]
        outer_scalar, outer_fermion = external[0][0], external[1][0]
        tensors = [([(0, 1)], ORIGINAL.E.array(list(row)))]
        for vertex in range(1, 5):
            tensors.append(([(vertex, 1), (vertex, 2)],
                            ORIGINAL.E.array((charge*left/2 if vertex != 4 else -charge*right/2).tolist())))
        for first, second in lines:
            if fields[first] != "M":
                continue
            if 0 in (first[0], second[0]):
                start, momentum = (0, 1), -k
            elif {first[0], second[0]} == {outer_scalar, outer_fermion}:
                start = first if first[0] == outer_scalar else second
                momentum = -k
            else:
                start = first if first[0] == inner_hol else second
                momentum = ell if start[1] == 1 else q-ell
            if first != start:
                momentum = -momentum
            slash = sum((momentum[index]*gamma[index] for index in range(len(gamma))), sp.zeros(charge.rows))
            tensors.append(([first, second], ORIGINAL.E.array((-sp.I*slash*charge.inv()).tolist())))
        value = OPEN.contract(tensors, [external[1]])
        # Only the genuine CLOSED original fermion loop uses Tr(1)=4.
        # Its integer hat-matrix realization has size copies.  The complete
        # external output row is neither normalized nor traced.
        total += sp.Matrix(1, charge.rows, [ORIGINAL.E.QQ_I.to_sympy(value[index])
                                          for index in range(charge.rows)])*record["wick_sign"]/factorial(3)/size
    expected = -sum(k[index]**2 for index in range(4, len(gamma)))*sum(
        ell[index]*(q[index]-ell[index]) for index in range(4))*row
    assert total == expected, (hat_directions, state_number, total, expected)
    return {"hat_directions": hat_directions, "constant_source_state": state_number,
            "literal_original_matchings": len(records), "full_open_row_entries": charge.rows,
            "original_expansion_factor": "1/3!; every original Yukawa half retained",
            "complete_numerator": "-hat(k)^2 * bar(ell) dot bar(k+p-ell) times the complete original plus-source row",
            "closed_loop_trace": "Original Tr(1)=4; normalization is used only on the genuine closed Majorana loop",
            "all_entries_agree": True}


def tensor_ratios(inner_bubbles):
    e, h = NESTED.epsilon, sp.Symbol("hat_p_squared_over_p_squared")
    if inner_bubbles == 0:
        one = e*(h-1)/2
        two = e*(-(1-e)**2-2*(1+e-e**2)*h+(1-e**2)*h**2)/(2*(3-2*e))
    else:
        assert inner_bubbles == 1
        one = e*(-(1-2*e)+2*(1-e)*h)/(2-3*e)
        two = e*(-(1-e)*(1-2*e)-2*(2-5*e**2)*h+2*(1-4*e**2)*h**2)/(3*(1+e)*(2-3*e))
    return one, two


def independent_tensor_ratios(inner_bubbles):
    e, h = NESTED.epsilon, sp.Symbol("hat_p_squared_over_p_squared")
    half_dimension = 2-e
    def beta(first, second):
        return sp.gamma(first)*sp.gamma(second)/sp.gamma(first+second)
    scalar = (sp.gamma((inner_bubbles+1)*e)*sp.gamma(1-e)*sp.gamma(1-(inner_bubbles+1)*e)
              /(sp.gamma(1+inner_bubbles*e)*sp.gamma(2-(inner_bubbles+2)*e)))
    a, b = sp.Integer(2), 1+inner_bubbles*e
    power = a+b-half_dimension
    one = (-e*sp.gamma(power-1)*beta(b+1-power, a+1-power)
           +h*sp.gamma(power)*beta(b+2-power, a-power))/(sp.gamma(a)*sp.gamma(b))
    b += 1
    power += 1
    two = (-e*(1-e)*sp.gamma(power-2)*beta(b+2-power, a+2-power)
           +h*sp.gamma(power-1)*(-e*(beta(b+3-power, a+1-power)+beta(b+1-power, a+3-power))
                                -2*beta(b+2-power, a+2-power))
           +h**2*sp.gamma(power)*beta(b+2-power, a+2-power))/(sp.gamma(a)*sp.gamma(b))
    return tuple(sp.factor(sp.simplify(sp.expand_func(value/scalar))) for value in (one, two))


def integrated_scalar_edge():
    e, log = NESTED.epsilon, NESTED.L
    h = sp.Symbol("hat_p_squared_over_p_squared")
    nested_one, nested_two = tensor_ratios(1)
    outer_one, outer_two = tensor_ratios(0)
    bubble = sum(value*e**power for power, value in NESTED.bare(1, 2).items())
    nested = sum(value*e**power for power, value in NESTED.bare(2, 2).items())
    bare = -((3-e)*nested_one-(1-e)*nested_two)*nested/(2*(3-2*e))
    strict = (outer_one/2-outer_two/6)*bubble/e
    finite = (outer_one-outer_two)*bubble/6
    expressions = {"bare": bare, "strict_proper_subtraction": bare+strict,
                   "including_original_scalar_restoration": bare+strict+finite}
    coefficients = {}
    for name, expression in expressions.items():
        expanded = sp.series(expression, e, 0, 1).removeO().expand()
        coefficients[name] = {str(power): str(sp.factor(expanded.coeff(e, power))) for power in (-2, -1, 0)}
    return {"outer_scalar_output_momentum": "exactly zero",
            "other_output_momentum": "arbitrary continued p with p^2>0, including independent bar p and hat p",
            "open_flavour_tensor": "sum_{a,n,r,s} y_{k j n} y_{ell a n} y_{i r s} bar_y^{a r s}",
            "outer_original_numerator": "+hat(k)^2 times the complete original source row",
            "inner_full_scalar_selfenergy": "-[(3-epsilon)(k+p)^2-(1-epsilon)hat(k+p)^2] B(k+p)/(2(3-2epsilon))",
            "exact_outer_one_hat_ratio_nested": str(nested_one),
            "exact_outer_two_hat_squares_ratio_nested": str(nested_two),
            "exact_outer_one_hat_ratio_contracted": str(outer_one),
            "exact_outer_two_hat_squares_ratio_contracted": str(outer_two),
            "bare_coefficient_in_existing_B2": str(sp.factor(-((3-e)*nested_one-(1-e)*nested_two)/(2*(3-2*e)))),
            "strict_proper_coefficient_in_existing_B1": str(sp.factor((outer_one/2-outer_two/6)/e)),
            "finite_restoring_coefficient_in_existing_B1": str(sp.factor((outer_one-outer_two)/6)),
            "Laurent_coefficients": coefficients,
            "overall_source_counterterm": "+1/(9 epsilon) times the displayed original flavour tensor and phi^k psi_plus^ell, in units (16 pi^2)^-2",
            "retained_finite_continued_coefficient": "1/27 +(11 h-h^2) log(p^2/mu^2)/36 +h^2/24 -65 h/72, h=hat p^2/p^2",
            "finite_coefficient_without_external_hat_tensor": "1/27",
            "proper_forests": [[], ["complete_original_mixed_scalar_selfenergy"]],
            "finite_bulk_normalization": "+bar_y*y*bar(q)^2/(6*16*pi^2); independent finite F phi phi coupling normalization remains zero",
            "kinematic_scope": "Evaluated ordinary source coefficient at zero scalar-output momentum. No general external-momentum form factor or complete Q2 is claimed."}


def composed_lower_flavour(name, factors):
    rename = {"i": "source_first", "j": "source_second"}
    copied = [(factor[0],)+tuple(rename.get(index, "loop_"+index if index.startswith("internal") else index)
                                 for index in factor[1:]) for factor in factors]
    if name == "calculated_psi_plus_psi_minus":
        copied += [("y", "source_second", "j", "source_internal"),
                   ("y", "source_first", "i", "source_internal")]
    else:
        copied += [("bar_y" if name == "calculated_barphi_F" else "y", "source_first", "j", "source_internal"),
                   ("y", "source_second", "i", "source_internal")]
    return canonical_factors(copied)


def certificate():
    result = census()
    checks = {}
    def check(name, value):
        checks[name] = bool(value)
        assert value, name
    check("only_two_original_ordinary_vertex_pools", len(result["ordinary_two_loop_source"]) == 2)
    for index, row in enumerate(result["ordinary_two_loop_source"]):
        check(f"ordinary_unique_y_cubed_bary_degree_{index}", total_grade(row["original_vertex_names"]) == (3, 1))
        for graph in row["topology_and_open_flavour_classes"]:
            check(f"ordinary_two_loop_degree_{index}_{len(checks)}", len(graph["canonical_original_graph"]["edges"])-5+1 == 2)
    for row in result["original_action_breaking_two_loop_families"]["P_F"]:
        check("raw_phi_F_grade_"+"_".join(row["original_vertex_names"]), total_grade(row["original_vertex_names"]) == (3, 1))
    for index, row in enumerate(result["actual_classical_partner_two_loop"]["P_F"]):
        check(f"actual_partner_phi_F_has_no_1PI_graph_{index}", not row["topology_and_open_flavour_classes"])
    for name, outputs in result["ordinary_one_loop_lower_source_operation"].items():
        check("lower_source_phi_F_has_no_1PI_graph_"+name,
              all(not row["topology_and_open_flavour_classes"] for row in outputs["P_F"]))

    target = selected_flavour()
    matching = []
    for pool in result["ordinary_two_loop_source"]:
        for graph in pool["topology_and_open_flavour_classes"]:
            if canonical_factors(graph["open_flavour_tensor"]) == target:
                matching.append({"original_pool": pool["original_vertex_names"], **graph})
    check("selected_open_flavour_has_exactly_two_original_graph_classes", len(matching) == 2)
    nonzero = [row for row in matching if not row["contains_original_scaleless_auxiliary_scalar_subloop"]]
    zero = [row for row in matching if row["contains_original_scaleless_auxiliary_scalar_subloop"]]
    check("selected_mixed_Majorana_scalar_selfenergy_48_literal_graphs", len(nonzero) == 1 and nonzero[0]["labelled_matchings"] == 48)
    check("selected_original_auxiliary_scalar_tadpole_32_literal_graphs", len(zero) == 1 and zero[0]["labelled_matchings"] == 32)
    check("selected_graph_has_only_its_complete_scalar_selfenergy_proper_divergence",
          len(nonzero[0]["proper_ultraviolet_candidates"]) == 1
          and nonzero[0]["proper_ultraviolet_candidates"][0]["external_species"] == ["P", "Pb"]
          and nonzero[0]["proper_ultraviolet_candidates"][0]["role"] == "bulk")
    for output, rows in result["actual_classical_partner_two_loop"].items():
        check("selected_open_flavour_absent_from_actual_partner_"+output,
              all(canonical_factors(graph["open_flavour_tensor"]) != target
                  for row in rows for graph in row["topology_and_open_flavour_classes"]))
    lower_audit = []
    for name, outputs in result["ordinary_one_loop_lower_source_operation"].items():
        for output, rows in outputs.items():
            for row in rows:
                for graph in row["topology_and_open_flavour_classes"]:
                    tensor = composed_lower_flavour(name, graph["open_flavour_tensor"])
                    lower_audit.append({"source": name, "output": output,
                                        "complete_composed_lower_source_flavour": tensor})
                    check(f"selected_tensor_absent_from_lower_source_{len(lower_audit)}", tensor != target)
    integrated = integrated_scalar_edge()
    epsilon, log = NESTED.epsilon, NESTED.L
    hat_ratio = sp.Symbol("hat_p_squared_over_p_squared")
    for inner in (0, 1):
        direct = independent_tensor_ratios(inner)
        for rank, (actual, expected) in enumerate(zip(direct, tensor_ratios(inner))):
            check(f"independent_complete_outer_hat_tensor_Gamma_ratio_{inner}_{rank}",
                  sp.simplify(actual-expected) == 0)
    open_scalar = QUADRATIC.open_scalar_coefficients(epsilon)["phi_barphi"]
    check("full_inner_open_scalar_matches_original_one_loop_packet",
          sp.simplify(open_scalar[0]*(1-hat_ratio)+open_scalar[1]*hat_ratio
                      +((3-epsilon)-(1-epsilon)*hat_ratio)/(2*(3-2*epsilon))) == 0)
    expected_finite = sp.Rational(1, 27)+(11*hat_ratio-hat_ratio**2)*log/36+hat_ratio**2/24-65*hat_ratio/72
    final = integrated["Laurent_coefficients"]["including_original_scalar_restoration"]
    check("prepared_selected_source_has_no_double_pole", sp.sympify(final["-2"]) == 0)
    check("prepared_selected_source_full_pole_is_local", sp.sympify(final["-1"]) == -sp.Rational(1, 9))
    check("full_finite_continued_selected_source_coefficient", sp.simplify(sp.sympify(final["0"])-expected_finite) == 0)
    check("finite_coefficient_without_external_hatted_tensor", sp.sympify(final["0"]).subs(hat_ratio, 0) == sp.Rational(1, 27))
    # Negative control: removing the inner hatted momentum before sewing
    # changes both a local source pole and its finite restored coefficient.
    nested_one, _ = tensor_ratios(1)
    outer_one, _ = tensor_ratios(0)
    bubble = sum(value*epsilon**power for power, value in NESTED.bare(1, 2).items())
    nested = sum(value*epsilon**power for power, value in NESTED.bare(2, 2).items())
    wrong = (-(3-epsilon)*nested_one*nested/(2*(3-2*epsilon))
             +(1/(2*epsilon)+sp.Rational(1, 6))*outer_one*bubble)
    wrong = sp.series(wrong, epsilon, 0, 1).removeO().expand()
    check("discarded_inner_hat_negative_control_pole", wrong.coeff(epsilon, -1) == -sp.Rational(1, 8))
    check("discarded_inner_hat_negative_control_finite",
          wrong.coeff(epsilon, 0).subs(hat_ratio, 0) == sp.Rational(1, 48))
    check("discarded_inner_hat_loses_finite_seven_over_432", sp.Rational(1, 27)-sp.Rational(1, 48) == sp.Rational(7, 432))
    radial_powers = {
        "outer_k_soft_q_nonzero": 1-2*epsilon,
        "inner_ell_soft_q_nonzero": 2-2*epsilon,
        "inner_ell_minus_q_soft_q_nonzero": 2-2*epsilon,
        "simultaneous_q_and_ell_soft": 1-4*epsilon,
        "simultaneous_k_and_one_inner_endpoint_soft": 4-4*epsilon,
        "strict_cograph_k_or_q_soft": 1-2*epsilon,
        "restoring_cograph_k_or_q_soft": 1-2*epsilon,
    }
    for region, power in radial_powers.items():
        check("IR_radial_power_above_minus_one_at_epsilon_zero_"+region, power.subs(epsilon, 0) > -1)
        check("IR_radial_power_common_open_strip_"+region,
              min(power.subs(epsilon, 0), power.subs(epsilon, sp.Rational(1, 2))) >= -1)
    replays = [literal_scalar_edge_replay(count, state) for count, state in itertools.product((1, 3), (0, 1))]
    check("four_complete_original_matrix_replays", len(replays) == 4 and all(row["all_entries_agree"] for row in replays))
    result.update({"schema": "stage30-original-two-loop-chiral-source-census-and-scalar-edge-v2",
                   "checks": checks, "check_count": len(checks), "all_checks_passed": True,
                   "scope": "Complete original massless, g=0 two-loop species/Wick-slot census for barphi_i psi_plus^j into phi^k psi^ell and both original breaking phi F / two-Majorana outputs; full open flavour orders and proper ultraviolet candidate subgraphs retained. One scalar-edge open-flavour coefficient is exactly integrated at zero scalar-output momentum, with its full proper and overall source subtractions and known finite bulk restoration. Other classes and generic scalar-output momentum remain separate.",
                   "selected_full_open_flavour_graph_audit": matching,
                   "composed_lower_source_flavour_audit": lower_audit,
                   "independent_literal_selected_graph_replays": replays,
                   "exact_integrated_scalar_edge": integrated,
                   "infrared_region_audit": {"radial_powers": {name: str(value) for name, value in radial_powers.items()},
                                               "common_reduced_Gamma_strip": "0 < Re(epsilon) < 1/2",
                                               "original_inner_tensor_warning": "The unsplit original fermion scalar-selfenergy integrand is quadratically ultraviolet divergent near epsilon=0. Its dimensional tensor integral is defined meromorphically before reduction; the stated strip is for the exact reduced scalar-bubble and outer integrals, not absolute convergence of that unsplit bare subintegral.",
                                               "infrared_conclusion": "All original soft regions and both strict/restoring cographs are integrable near epsilon=0 at fixed p^2>0. The displayed source poles are ultraviolet; no exceptional-momentum infrared pole is used as a source counterterm."},
                   "ordinary_identical_vertex_expansion_factors": {"three_holomorphic_Yukawa_one_antiholomorphic_Yukawa": "1/3! times four original Majorana vertex halves",
                                                                   "two_holomorphic_Yukawa_one_auxiliary_of_each_chirality": "1/2! times four original vertex halves"},
                   "classical_partner_coefficient": "-i sqrt(2)/2 * bar_y^{jmn} barphi_i barphi_m barphi_n",
                   "bulk_bracket_phi_F_exclusion": "The source bulk antibracket retains its explicit barred scalar barphi_i, so it cannot produce the unbarred phi^k F^ell output. Original gaugeless antifield vertices have one dynamical leg and no 1PI loop correction.",
                   "source_completion": "The explicit barphi_i barF-antifield^j source has one dynamical leg and supports no ordinary 1PI loop. It remains in the true classical partner and bulk bracket."})
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = certificate()
    encoded = (json.dumps(result, indent=2)+"\n").encode()
    target = Path(__file__).with_suffix(".json.gz")
    if args.check:
        assert gzip.decompress(target.read_bytes()) == encoded, "Original two-loop source census changed"
    else:
        target.write_bytes(gzip.compress(encoded, mtime=0))
    print(json.dumps({"all_checks_passed": True, "check_count": result["check_count"],
                      "ordinary_pools": [{"vertices": row["original_vertex_names"],
                                          "counts": row["status_counts"],
                                          "classes": len(row["topology_and_open_flavour_classes"])}
                                         for row in result["ordinary_two_loop_source"]],
                      "raw_pools": {name: len(rows) for name, rows in result["original_action_breaking_two_loop_families"].items()}}), flush=True)


if __name__ == "__main__":
    main()
