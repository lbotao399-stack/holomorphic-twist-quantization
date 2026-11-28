#!/usr/bin/env python3
"""Exhaustive field-species census for the leading f*f*f BMHV Q2 channel.

Input: the field part of the three completed field-strength sources.
Output: one original Majorana gaugino and one original gauge vector.
Both E_(fff) and Delta0 tensor fff are counted at order g^3, including
all nonlinear source choices, three-/four-gluon vertices and ghosts.

The census retains labelled Wick contractions and their fermion signs.
It does not evaluate their spinor/color numerators or replace them by
heat-kernel values. Candidate proper UV subgraphs include composite-source
subgraphs. This is not a complete physical Q2 calculation.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import json

VERTICES = {
    "gg": (("L", "V", "L"), 1),
    "3g": (("V", "V", "V"), 1),
    "ghost": (("cb", "V", "c"), 1),
    "4g": (("V", "V", "V", "V"), 2),
}
PARITY = {"L": 1, "V": 0, "c": 1, "cb": 1}
DIMENSION = {"L": Fraction(3, 2), "V": Fraction(1), "c": Fraction(0), "cb": Fraction(2)}
checks = {}


def check(name, value):
    checks[name] = bool(value)
    if not value:
        raise AssertionError(name)


def compatible(a, b):
    return (a == b and a in ("L", "V")) or {a, b} == {"c", "cb"}


@lru_cache(None)
def pairings(fields):
    if not fields:
        return ((),)
    first = fields[0]
    answer = []
    for j in range(1, len(fields)):
        if not compatible(first, fields[j]):
            continue
        kept = tuple(k for k in range(1, len(fields)) if k != j)
        for remaining in pairings(tuple(fields[k] for k in kept)):
            answer.append(((0, j),) + tuple((kept[a], kept[b]) for a, b in remaining))
    return tuple(answer)


def connected(vertices, edges):
    vertices = set(vertices)
    if not vertices:
        return False
    reached = {min(vertices)}
    while True:
        old = set(reached)
        for a, b in edges:
            if a in reached or b in reached:
                reached.add(a)
                reached.add(b)
        if old == reached:
            return reached == vertices


def one_particle_irreducible(vertices, edges):
    return connected(vertices, edges) and all(
        connected(vertices, edges[:j] + edges[j + 1:]) for j in range(len(edges)))


def bulk_families(coupling_order):
    if coupling_order == 0:
        yield ()
        return
    for length in range(1, coupling_order + 1):
        for sequence in combinations_with_replacement(VERTICES, length):
            if sum(VERTICES[v][1] for v in sequence) == coupling_order:
                yield sequence


def source_fields(nonlinear, evanescent_position=None):
    fields = []
    for position, flag in enumerate(nonlinear):
        if position == evanescent_position:
            fields.extend(("V", "L") if flag else ("L",))
        else:
            fields.extend(("V", "V") if flag else ("V",))
    return tuple(fields)


def fermion_sign(flat_fields, pairs, externals):
    order = [index for edge in pairs for index in edge] + list(externals)
    fermions = [index for index in order if PARITY[flat_fields[index]]]
    return (-1) ** sum(a > b for j, a in enumerate(fermions) for b in fermions[j + 1:])


def proper_subgraphs(terms, all_pairs, vertex_of, dimensions):
    """All proper, connected, 1PI, one-loop superficially divergent subgraphs."""
    rows = []
    for size in range(2, len(all_pairs)):
        for indices in combinations(range(len(all_pairs)), size):
            internal_pairs = tuple(all_pairs[j] for j in indices)
            edges = tuple((vertex_of[a], vertex_of[b]) for a, b in internal_pairs)
            vertices = sorted({v for edge in edges for v in edge})
            if len(edges) - len(vertices) + 1 != 1:
                continue
            if not one_particle_irreducible(vertices, edges):
                continue
            used = {slot for edge in internal_pairs for slot in edge}
            external_fields = []
            offset = 0
            for vi, term in enumerate(terms):
                if vi in vertices:
                    external_fields.extend(field for si, field in enumerate(term) if offset + si not in used)
                offset += len(term)
            degree = Fraction(4) + sum(dimensions[v] - 4 for v in vertices)
            degree -= sum(DIMENSION[f] for f in external_fields)
            if degree >= 0:
                rows.append({"edges": list(indices), "vertices": vertices,
                             "external_fields": external_fields, "superficial_degree": str(degree),
                             "contains_composite_source": any(dimensions[v] >= 6 for v in vertices),
                             "contains_breaking": any(dimensions[v] == Fraction(9, 2) for v in vertices)})
    return rows


def family(mechanism, nonlinear, sequence, position=None):
    source = source_fields(nonlinear, position)
    if mechanism == "E":
        terms = [source] + [VERTICES[v][0] for v in sequence]
        dimensions = [Fraction(13, 2)] + [Fraction(4)] * len(sequence)
    else:
        # The odd breaking precedes the composite source, as in stage25.
        terms = [("L", "L", "L"), source] + [VERTICES[v][0] for v in sequence]
        dimensions = [Fraction(9, 2), Fraction(6)] + [Fraction(4)] * len(sequence)
    flat = tuple(f for term in terms for f in term)
    vertex_of = tuple(vi for vi, term in enumerate(terms) for _ in term)
    counts = Counter()
    skeletons = {}
    fermion_signs = Counter()
    subgraph_counts = Counter()
    for ext_L in (j for j, f in enumerate(flat) if f == "L"):
        for ext_V in (j for j, f in enumerate(flat) if f == "V"):
            remaining = tuple(j for j in range(len(flat)) if j not in (ext_L, ext_V))
            for local_pairs in pairings(tuple(flat[j] for j in remaining)):
                pairs = tuple((remaining[a], remaining[b]) for a, b in local_pairs)
                edges = tuple((vertex_of[a], vertex_of[b]) for a, b in pairs)
                counts["compatible_labelled_pairings"] += 1
                if not connected(range(len(terms)), edges):
                    counts["disconnected"] += 1
                    continue
                check("all_connected_graphs_have_two_loops", len(edges) - len(terms) + 1 == 2)
                if not one_particle_irreducible(range(len(terms)), edges):
                    counts["connected_one_particle_reducible"] += 1
                    continue
                if any(a == b for a, b in edges):
                    counts["one_particle_irreducible_with_massless_tadpole"] += 1
                    continue
                counts["tadpole_free_one_particle_irreducible"] += 1
                sign = fermion_sign(flat, pairs, (ext_L, ext_V))
                fermion_signs[str(sign)] += 1
                matrix = [[0] * len(terms) for _ in terms]
                for a, b in edges:
                    matrix[a][b] += 1
                    matrix[b][a] += 1
                edge_species = tuple(sorted((min(vertex_of[a], vertex_of[b]),
                                             max(vertex_of[a], vertex_of[b]),
                                             "ghost" if flat[a] in ("c", "cb") else flat[a])
                                            for a, b in pairs))
                key = repr((tuple(tuple(row) for row in matrix), edge_species,
                            vertex_of[ext_L], vertex_of[ext_V]))
                if key not in skeletons:
                    subgraphs = proper_subgraphs(terms, pairs, vertex_of, dimensions)
                    skeletons[key] = {"adjacency": matrix,
                                      "edge_species": [list(edge) for edge in edge_species],
                                      "external_L_vertex": vertex_of[ext_L],
                                      "external_V_vertex": vertex_of[ext_V],
                                      "representative_pairs": [list(edge) for edge in pairs],
                                      "representative_fermion_sign": sign,
                                      "proper_candidate_UV_subgraphs": subgraphs,
                                      "labelled_pairings": 0}
                skeletons[key]["labelled_pairings"] += 1
                subgraphs = skeletons[key]["proper_candidate_UV_subgraphs"]
                subgraph_counts[str(len(subgraphs))] += 1
    return {"mechanism": mechanism, "nonlinear_source_flags": list(nonlinear),
            "evanescent_source_position": position, "ordinary_vertices": list(sequence),
            "ordered_fields": [list(term) for term in terms],
            "counts": dict(counts), "fermion_sign_counts": dict(fermion_signs),
            "candidate_subgraph_count_distribution": dict(subgraph_counts),
            "skeletons": list(skeletons.values())}


def main():
    rows = []
    for position in range(3):
        for flags in product((0, 1), repeat=3):
            for seq in bulk_families(3 - sum(flags)):
                rows.append(family("E", flags, seq, position))
    for flags in product((0, 1), repeat=3):
        if sum(flags) > 2:
            continue
        for seq in bulk_families(2 - sum(flags)):
            rows.append(family("Delta0", flags, seq))
    counts = Counter()
    mechanisms = {}
    for mechanism in ("E", "Delta0"):
        cc = Counter()
        for row in rows:
            if row["mechanism"] == mechanism:
                cc.update(row["counts"])
                counts.update(row["counts"])
        mechanisms[mechanism] = dict(cc)
    check("151_source_vertex_families", len(rows) == 151)
    check("132_direct_source_families", sum(row["mechanism"] == "E" for row in rows) == 132)
    check("19_double_insertion_families", sum(row["mechanism"] == "Delta0" for row in rows) == 19)
    check("every_pairing_classified", counts["compatible_labelled_pairings"] ==
          counts["disconnected"] + counts["connected_one_particle_reducible"]
          + counts["one_particle_irreducible_with_massless_tadpole"]
          + counts["tadpole_free_one_particle_irreducible"])
    check("direct_and_double_mechanisms_nonempty", all(mechanisms[m]["tadpole_free_one_particle_irreducible"] > 0
                                                       for m in mechanisms))
    surviving = [row for row in rows if row["counts"].get("tadpole_free_one_particle_irreducible", 0)]
    check("ghost_internal_graphs_not_omitted", any("ghost" in row["ordinary_vertices"] for row in surviving))
    check("quartic_internal_graphs_not_omitted", any("4g" in row["ordinary_vertices"] for row in surviving))
    check("nonlinear_source_graphs_not_omitted", any(sum(row["nonlinear_source_flags"]) for row in surviving))
    check("composite_UV_subgraphs_present", any(sub["contains_composite_source"]
          for row in surviving for skel in row["skeletons"] for sub in skel["proper_candidate_UV_subgraphs"]))
    check("ordinary_UV_subgraphs_present", any(not sub["contains_composite_source"]
          for row in surviving for skel in row["skeletons"] for sub in skel["proper_candidate_UV_subgraphs"]))
    output = {"scope": "Original field-species and graph census for E_(f*f*f), Delta0 tensor f*f*f -> L V at two loops and g^3; tensor amplitudes not evaluated",
              "all_original_Majorana_and_vector_indices": "retained symbolically; no on-shell or planar condition is imposed by this census",
              "source_completion_boundary": "This census covers the source field part and its evanescent closure; additional original antifield outputs require the full BV vertex extension.",
              "coupling_count_proof": "Direct: r+V3+2V4=3. Double insertion: r+V3+2V4=2 plus the one g in Delta0. Both follow from 2I=sum(valences)-2 and I-V+1=2.",
              "massless_tadpoles": "Recorded separately, then excluded from the candidate amplitude list because dimensional regularization sets their polynomial scaleless integrals to zero.",
              "counting_convention": "Every slot and the external L,V positions are labelled. No vertex factorial, color symmetry factor or automorphism division is applied. Counts are not diagram amplitudes.",
              "total_counts": dict(counts), "mechanism_counts": mechanisms,
              "nonempty_source_vertex_families": len(surviving),
              "skeleton_count": sum(len(row["skeletons"]) for row in rows),
              "families": rows, "check_count": len(checks),
              "all_checks_pass": all(checks.values()), "checks": checks,
              "remaining_for_Q2": ["Evaluate all original Majorana, Lorentz and color numerators with open evanescent words retained.",
                                    "Insert complete one-loop bulk and composite-source counterterms at every recorded UV subgraph.",
                                    "Evaluate remaining primitive two-loop masters and include finite restoring terms.",
                                    "Add the complete antifield source sector and compare in the prescribed source normalization."]}
    Path(__file__).with_suffix(".json").write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({k: output[k] for k in ("total_counts", "mechanism_counts", "nonempty_source_vertex_families", "skeleton_count", "check_count", "all_checks_pass")}, indent=2))


if __name__ == "__main__":
    main()
