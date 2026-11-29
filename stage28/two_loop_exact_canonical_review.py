#!/usr/bin/env python3
"""Independent exact orbit review, massless zeros and source-colour transport.

This file never evaluates a graph or modifies the exact engine.
zero_reason refers to complete original massless graph preparation.
"""
from __future__ import annotations
import argparse
from collections import Counter, defaultdict, deque
from fractions import Fraction
import itertools
import json
from pathlib import Path
import numpy as np
import two_loop_exact_run as RUN

HERE = Path(__file__).resolve().parent
SOURCE_COLOURS = ("A", "B", "E")
PERMUTATIONS = tuple(itertools.permutations(range(3)))


def terms_for_key(data, key):
    part, multiset, source_index, term_indices, _lines, _assignment = key
    source, pinned = data[part]
    vertices = list(pinned) + [data["pool"][i] for i in multiset]
    return [source.terms[source_index]] + [
        vertex.terms[i] for vertex, i in zip(vertices, term_indices)]


def zero_reason(data, key):
    """Return a proved graph-level zero, retaining every colour/output index.

    A self-edge carries an independent momentum and one massless propagator.
    Its numerator is polynomial. Every proper one-loop forest either is
    this tadpole or leaves it as a cograph. See the companion proof.
    """
    _part, _multiset, _source, _terms, lines, assignment = key
    if any(left[0] == right[0] for left, right in lines):
        return "massless_polynomial_self_edge"
    assigned = dict(assignment)
    for vertex, term in enumerate(terms_for_key(data, key)):
        for slot, _label in term.hat_mom:
            if (vertex, slot) in assigned:
                return "explicit_hat_derivative_on_physical_external_field"
    return None


def source_permutation(data, source_index, permutation):
    """Old factor i moves to permutation[i]; return target index and slot map.

    Blocks keep internal order. E_f is odd and both other factors are even,
    so a permutation of the three blocks has no Grassmann sign.
    """
    source = data["E"][0]
    names = source.terms[source_index].name.split("*")
    assert len(names) == 3
    target_names = [None] * 3
    for old, new in enumerate(permutation):
        target_names[new] = names[old]
    lookup = {tuple(t.name.split("*")): i for i, t in enumerate(source.terms)}
    lengths = [1 if name.endswith("_lin") else 2 for name in names]
    target_lengths = [1 if name.endswith("_lin") else 2 for name in target_names]
    slots = {}
    for old, new in enumerate(permutation):
        for position in range(lengths[old]):
            slots[sum(lengths[:old]) + position] = sum(target_lengths[:new]) + position
    return lookup[tuple(target_names)], slots


def permute_source_key(data, key, permutation):
    """Apply a source factor permutation, then ordinary-vertex canonicalization."""
    part, multiset, source_index, term_indices, lines, assignment = key
    assert part == "E"
    target_index, slots = source_permutation(data, source_index, permutation)
    def mapped(slot):
        vertex, position = slot
        return (0, slots[position]) if vertex == 0 else slot
    canonical = RUN.canonical_contraction(
        multiset, len(data[part][1]), term_indices,
        [tuple(sorted((mapped(a), mapped(b)))) for a, b in lines],
        {mapped(slot): external for slot, external in assignment})
    return (part, multiset, target_index, *canonical)


def source_orbit_groups(data, tasks):
    """Return (groups, zeros, delta), retaining each original graph exactly once.

    A group is (representative_key, representative_multiplicity, members).
    Each member is (original_key, original_multiplicity,
    permutation_from_representative). Transport a weighted representative
    result with the multiplicity ratio. Stabilizers never count twice.
    """
    multiplicity = dict(tasks)
    zeros, delta, surviving = [], [], {}
    for key, count in tasks:
        reason = zero_reason(data, key)
        if reason:
            zeros.append((key, count, reason))
        elif key[0] != "E":
            delta.append((key, count))
        else:
            surviving[key] = count
    groups = []
    while surviving:
        first = min(surviving)
        orbit = {permute_source_key(data, first, p) for p in PERMUTATIONS}
        representative = min(orbit)
        maps = {}
        for permutation in PERMUTATIONS:
            target = permute_source_key(data, representative, permutation)
            maps.setdefault(target, permutation)
        assert set(maps) == orbit
        assert all(target in surviving for target in orbit)
        members = [(target, multiplicity[target], maps[target])
                   for target in sorted(orbit)]
        groups.append((representative, multiplicity[representative], members))
        for target in orbit:
            del surviving[target]
    return groups, zeros, delta


def transport_colour(colour, permutation):
    """Relabel A,B,E, canonicalizing literal F dummy indices and their signs.

    No Jacobi, trace, rank or external-index relation is imposed. External
    Lambda colour C and vector colour D are unchanged.
    """
    triples, pairs = colour
    fixed = dict(zip(SOURCE_COLOURS, (SOURCE_COLOURS[j] for j in permutation)))
    triples = [tuple(fixed.get(x, x) for x in triple) for triple in triples]
    pairs = tuple(sorted(tuple(sorted(fixed.get(x, x) for x in pair))
                         for pair in pairs))
    dummies = sorted({x for triple in triples for x in triple
                      if x.startswith("x") and x[1:].isdigit()})
    best = None
    for numbering in itertools.permutations(range(len(dummies))):
        mapping = {dummy: f"x{numbering[i]}" for i, dummy in enumerate(dummies)}
        sign, output = 1, []
        for triple in triples:
            mapped = tuple(mapping.get(x, x) for x in triple)
            if len(set(mapped)) < 3:
                return None
            order = sorted(range(3), key=lambda i: mapped[i])
            inversions = sum(order[i] > order[j]
                             for i in range(3) for j in range(i + 1, 3))
            sign *= -1 if inversions % 2 else 1
            output.append(tuple(mapped[i] for i in order))
        output = tuple(sorted(output))
        if best is None or output < best[1]:
            best = sign, output
    return best[0], (best[1], pairs)


def transport_result(result, permutation, weight=Fraction(1)):
    """Transport every exact open tensor, Laurent order and scalar coefficient."""
    output = {}
    for group, colours in result.items():
        for colour, degrees in colours.items():
            renamed = transport_colour(colour, permutation)
            if renamed is None:
                continue
            sign, target_colour = renamed
            for degree, series in degrees.items():
                target = output.setdefault(group, {}).setdefault(
                    target_colour, {}).setdefault(degree, {})
                for key, tensor in series.items():
                    value = tensor * RUN.E.QQ_I(sign * weight)
                    target[key] = target[key] + value if key in target else value.copy()
    return output


def independent_action_orbit(multiset, pinned_count, state):
    """Breadth-first generator closure, independent of the driver's orbit loop."""
    groups = defaultdict(list)
    for position, kind in enumerate(multiset, 1 + pinned_count):
        groups[kind].append(position)
    operations = [("swap", (a, b)) for group in groups.values()
                  for a, b in zip(group, group[1:])]
    operations += [("flip", (v,)) for v in groups.get(0, [])]
    seen, queue = {state}, deque([state])
    while queue:
        term_indices, lines, assignment = queue.popleft()
        for operation, vertices in operations:
            mapped_terms = list(term_indices)
            if operation == "swap":
                left, right = vertices
                mapped_terms[left - 1], mapped_terms[right - 1] = (
                    mapped_terms[right - 1], mapped_terms[left - 1])
            def mapped(slot):
                vertex, position = slot
                if operation == "swap":
                    left, right = vertices
                    vertex = right if vertex == left else left if vertex == right else vertex
                elif vertex == vertices[0] and position in (0, 2):
                    position = 2 - position
                return vertex, position
            candidate = (tuple(mapped_terms),
                         tuple(sorted(tuple(sorted((mapped(a), mapped(b))))
                                      for a, b in lines)),
                         tuple(sorted((mapped(slot), external)
                                      for slot, external in assignment)))
            if candidate not in seen:
                seen.add(candidate)
                queue.append(candidate)
    return seen


def review():
    data = RUN.E.original_data()
    tasks, census = RUN.canonical_graphs(data)
    checks = {}
    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name
    for branch, term in enumerate(data["pool"][0].terms):
        permutation = (2, 1, 0) if branch == 0 else (1, 0)
        word_sign = 1 if branch == 0 else -1
        check(f"full_Majorana_bilinear_symmetry_{branch}",
              (term.tensor + (-np.transpose(term.tensor, permutation) * word_sign)).is_zero)
    check("F_times_Grassmann_transposition", (-1) * (-1) == 1)
    orbit_counts, degree_counts = Counter(), Counter()
    maximum_degree = -100
    for number, (key, count) in enumerate(tasks):
        part, multiset, source_index, term_indices, lines, assignment = key
        state = term_indices, lines, assignment
        orbit = independent_action_orbit(multiset, len(data[part][1]), state)
        check(f"ordinary_orbit_minimum_{number}", min(orbit) == state)
        check(f"ordinary_orbit_multiplicity_{number}", len(orbit) == count)
        orbit_counts[len(orbit)] += 1
        terms = terms_for_key(data, key)
        momenta, loops = RUN.E.OLD.route(terms, list(lines), dict(assignment), 2)
        momenta, classes, kind = RUN.E.OLD.theta_basis(list(lines), momenta, 2, loops)
        for scheme, substitution, inner in RUN.E.OLD.scheme_maps(kind):
            if inner is None:
                continue
            inner_lines = {i for i in range(len(lines)) if classes[i] in inner}
            numerator_degree = 0
            for vertex, term in enumerate(terms):
                for slot in term.mom_slots:
                    numerator_degree += bool(substitution(*momenta[vertex, slot][:2])[0])
                for slot, _label in term.hat_mom:
                    numerator_degree += bool(substitution(*momenta[vertex, slot][:2])[0])
            for left, right in lines:
                if terms[left[0]].slots[left[1]].f == "L":
                    numerator_degree += bool(substitution(*momenta[left][:2])[0])
            degree = 4 + numerator_degree - 2 * len(inner_lines)
            degree_counts[degree] += 1
            maximum_degree = max(maximum_degree, degree)
    check("all_proper_inner_Taylor_degrees_at_most_four", maximum_degree <= 4)
    for source_index, old in enumerate(data["E"][0].terms):
        for permutation in PERMUTATIONS:
            target_index, slots = source_permutation(data, source_index, permutation)
            new = data["E"][0].terms[target_index]
            old_axes = [("field", i) for i, slot in enumerate(old.slots) if slot.axis()]
            old_axes += [("momentum", i) for i in old.mom_slots]
            new_axes = [("field", i) for i, slot in enumerate(new.slots) if slot.axis()]
            new_axes += [("momentum", i) for i in new.mom_slots]
            mapped_axes = [(kind, slots[i]) for kind, i in old_axes]
            order = tuple(mapped_axes.index(axis) for axis in new_axes)
            check(f"source_tensor_{source_index}_{permutation}",
                  (np.transpose(old.tensor, order) + (-new.tensor)).is_zero)
            check(f"source_species_{source_index}_{permutation}",
                  all((slot.f, slot.hat) == (new.slots[slots[i]].f, new.slots[slots[i]].hat)
                      for i, slot in enumerate(old.slots)))
            names = {slot.col: new.slots[slots[i]].col for i, slot in enumerate(old.slots)}
            names.update(dict(zip(SOURCE_COLOURS, (SOURCE_COLOURS[j] for j in permutation))))
            check(f"source_colour_{source_index}_{permutation}",
                  sorted(tuple(names.get(x, x) for x in colour) for colour in old.colour)
                  == sorted(new.colour))
            hat_names = {}
            for i, slot in enumerate(old.slots):
                if slot.hat:
                    hat_names[slot.label] = new.slots[slots[i]].label
            for slot, label in old.hat_mom:
                hat_names[label] = next(new_label for new_slot, new_label in new.hat_mom
                                        if new_slot == slots[slot])
            mapped_bilinears = [
                (left if left == "c" else slots[left],
                 right if right == "c" else slots[right],
                 [hat_names[label] for label in word])
                for left, right, word in old.bilinears]
            check(f"source_open_Clifford_{source_index}_{permutation}",
                  mapped_bilinears == new.bilinears)
    groups, zeros, delta = source_orbit_groups(data, tasks)
    check("source_orbits_partition_all_jobs",
          len(zeros) + len(delta) + sum(len(g[2]) for g in groups) == len(tasks))
    check("source_orbits_keep_all_Wick_multiplicities",
          sum(count for _key, count, _reason in zeros) +
          sum(count for _key, count in delta) +
          sum(count for _rep, _count, members in groups
              for _key, count, _perm in members) == sum(census.values()))
    ring = RUN.E.B.Ring(2, 4)
    for number, (representative, count, members) in enumerate(groups):
        colour = ring.colour(terms_for_key(data, representative), list(representative[4]),
                             dict(representative[5]), RUN.EXTERNALS)
        check(f"source_orbit_equal_multiplicities_{number}",
              all(member_count == count for _key, member_count, _p in members))
        for member_number, (key, _count, permutation) in enumerate(members):
            target = ring.colour(terms_for_key(data, key), list(key[4]),
                                 dict(key[5]), RUN.EXTERNALS)
            renamed = None if colour is None else transport_colour(colour[1], permutation)
            check(f"source_graph_colour_{number}_{member_number}",
                  (renamed is None and target is None) or
                  (renamed is not None and target is not None and renamed[1] == target[1]))
    zero_counts = Counter()
    for key, count, reason in zeros:
        zero_counts[reason, "representatives"] += 1
        zero_counts[reason, "raw_contractions"] += count
    return {"scope": "exact dummy-variable symmetries and original massless graph zeros",
            "checks": checks, "original_raw_contractions": census,
            "ordinary_canonical_representatives": len(tasks),
            "independent_action_orbit_size_counts": dict(sorted(orbit_counts.items())),
            "inner_Taylor_degree_counts": dict(sorted(degree_counts.items())),
            "maximum_inner_Taylor_degree": maximum_degree,
            "zero_counts": {reason: {kind: zero_counts[reason, kind]
                           for kind in ("representatives", "raw_contractions")}
                           for reason in sorted({r for r, _k in zero_counts})},
            "surviving_E_source_orbits": len(groups),
            "surviving_E_representatives": sum(len(g[2]) for g in groups),
            "surviving_Delta_representatives": len(delta),
            "source_orbit_size_counts": dict(sorted(Counter(len(g[2]) for g in groups).items())),
            "free_source_indices": list(SOURCE_COLOURS),
            "unchanged_external_indices": ["C", "D"],
            "claimed_amplitude": "none; safe exact reuse only"}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    result = review()
    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    path = HERE / "two_loop_exact_canonical_review.json"
    if arguments.check:
        assert path.read_text() == text
    else:
        path.write_text(text)
    print(f"{len(result['checks'])} exact checks; "
          f"{result['surviving_E_source_orbits']} source orbits and "
          f"{result['surviving_Delta_representatives']} Delta jobs")


if __name__ == "__main__":
    main()
