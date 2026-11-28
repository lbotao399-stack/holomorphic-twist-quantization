#!/usr/bin/env python3
"""Original two-loop coloured-partner graphs for the completed sources.

The ordinary gauge partner is kept explicitly and sewn to the original
rigid ghost/antighost mixing. Literal original graph and proper-cycle
enumeration checks the endpoint proof before integration or pole choice.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
import gzip
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage28"))
sys.path.insert(0, str(ROOT / "stage25"))
from chiral_mixed_source_matching import ACTION, graphs, connected
from chiral_open_selfenergy import hats
import conventions as CV
import recovery_clifford as CLIFF


def proper_cycles(lines):
    for number in range(1, len(lines)):
        for chosen in combinations(range(len(lines)), number):
            sub = [lines[i] for i in chosen]
            vertices = sorted({slot[0] for line in sub for slot in line})
            if number - len(vertices) + 1 != 1:
                continue
            translate = {v: i for i, v in enumerate(vertices)}
            translated = [((translate[a[0]], a[1]), (translate[b[0]], b[1])) for a, b in sub]
            if not connected(len(vertices), translated):
                continue
            if not all(connected(len(vertices), translated, j) for j in range(number)):
                continue
            yield chosen


def certificate():
    checks, records = {}, []
    counterterm_records = []
    classes, cycles, totals = Counter(), Counter(), Counter()

    def check(name, truth):
        checks[name] = bool(truth)
        assert truth, name

    def zero(name, matrix):
        check(name, matrix.applyfunc(sp.expand) == sp.zeros(matrix.rows, matrix.cols))

    # Literal off-shell source completion: the field-strength variation
    # is minus the full BARRED fermion equation-of-motion polynomial.
    # Its antifield supplies that polynomial with the opposite sign.
    p4 = sp.symbols("tree_p0:4")
    vector4 = sp.Matrix(sp.symbols("tree_V0:4"))
    fermion4 = sp.Matrix(sp.symbols("tree_L0:4"))
    qvector = [sp.I * (CV.XI4.T * CV.C4 * CV.GAMMA[mu] * fermion4)[0] for mu in range(4)]
    pplus = [sum(CV.SIG[mu][0, a] * sp.I * p4[mu] for mu in range(4)) for a in range(2)]
    qplus = [sum(CV.SIG[mu][0, a] * qvector[mu] for mu in range(4)) for a in range(2)]
    vplus = [sum(CV.SIG[mu][0, a] * vector4[mu] for mu in range(4)) for a in range(2)]
    field_linear = sp.expand(sp.I * (pplus[0] * qplus[1] - pplus[1] * qplus[0]) / 2)
    field_nonlinear = sp.expand(sp.I * (vplus[0] * qplus[1] - vplus[1] * qplus[0]) / 2)
    antifield_linear = sp.expand(sum((CV.C4 * CV.GAMMA[mu] * fermion4)[CV.L_MINUS] * sp.I * p4[mu] for mu in range(4)))
    antifield_nonlinear = sp.expand(sum((CV.C4 * CV.GAMMA[mu] * fermion4)[CV.L_MINUS] * vector4[mu] for mu in range(4)))
    check("literal_linear_completed_source_antibracket_cancellation", sp.expand(field_linear + antifield_linear) == 0)
    check("literal_nonlinear_completed_source_antibracket_cancellation", sp.expand(field_nonlinear + antifield_nonlinear) == 0)
    check("field_strength_derivative_partner_is_not_deleted", field_linear != 0)
    check("field_strength_interaction_partner_is_not_deleted", field_nonlinear != 0)

    pure = [row for row in ACTION if row[0] in ("gg", "VVV", "ghost", "VVVV")]
    source_cases = (
        ("fbarlambda2_linear", ("c", "V", "L", "L"), 1, ("L", "V")),
        ("fbarlambda2_nonlinear", ("c", "V", "V", "L", "L"), 2, ("L", "V")),
        ("barlambda3", ("c", "L", "L", "L"), 1, ("L", "L")),
    )
    graph_number = 0
    for source_name, source, source_order, output in source_cases:
        for length in range(3):
            for indices in combinations_with_replacement(range(len(pure)), length):
                action = [pure[i] for i in indices]
                if source_order + sum(v[2] for v in action) != 3:
                    continue
                vertices = [source] + [v[1] for v in action] + [("cb", "L")]
                names = ["source"] + [v[0] for v in action] + ["mixing"]
                mix = len(vertices) - 1
                family = []
                for fields, external, lines in graphs(vertices, 2, loops=2):
                    if sorted(fields[slot] for slot in external) != sorted(output):
                        continue
                    graph_number += 1
                    number = graph_number
                    partner = {a: b for a, b in lines}
                    partner.update({b: a for a, b in lines})
                    check(f"mixing_is_internal_{number}", (mix, 0) not in external and (mix, 1) not in external)
                    # The first fermion propagator is cancelled by the
                    # full mixing slash. Follow the actual remaining path.
                    current = partner[mix, 1]
                    vertex_path, vector_slots = [], []
                    visited = set()
                    while current[0] != 0 and current not in external:
                        check(f"path_only_original_gg_{number}_{len(vertex_path)}", names[current[0]] == "gg")
                        check(f"no_closed_Xi_path_{number}_{len(vertex_path)}", current not in visited)
                        visited.add(current)
                        vertex_path.append(current[0])
                        vector_slots.append(next((current[0], j) for j, f in enumerate(vertices[current[0]]) if f == "V"))
                        other = next((current[0], j) for j, f in enumerate(vertices[current[0]]) if f == "L" and j != current[1])
                        if other in external:
                            current = other
                            break
                        current = partner[other]
                    check(f"at_most_two_gg_on_Xi_path_{number}", len(vertex_path) <= 2)
                    if current[0] == 0:
                        if len(vertex_path) == 0:
                            proof = "mixing reaches dotted source directly"
                        elif len(vertex_path) == 1:
                            proof = "one gamma and one propagator reaches dotted source"
                        else:
                            first, second = vector_slots
                            paired = partner.get(first) == second
                            barred = all(slot in external or partner[slot][0] == 0 for slot in vector_slots)
                            check(f"two_vector_ownership_{number}", paired or barred)
                            proof = ("two-vertex path with its vector indices paired" if paired
                                     else "two-vertex path with both vector indices barred")
                    else:
                        check(f"Xi_path_ends_external_{number}", current in external)
                        direct_pairs = [line for line in lines
                                        if line[0][0] == line[1][0] == 0
                                        and fields[line[0]] == fields[line[1]] == "L"]
                        if direct_pairs:
                            proof = "external Xi path and direct dotted-source propagator"
                        elif len(vertex_path) == 1:
                            vector = vector_slots[0]
                            if vector in external or partner[vector][0] == 0:
                                proof = "external Xi path and separate barred-vector dotted-pair zero"
                            else:
                                check(f"external_path_vector_reaches_other_gg_{number}", names[partner[vector][0]] == "gg")
                                proof = "paired vector: barred dotted-pair zero or hatted Xi endpoint zero"
                        else:
                            check(f"external_Xi_path_has_two_vertices_{number}", len(vertex_path) == 2)
                            # With all action fermion vertices on the Xi
                            # path, a remaining internal source pair is a
                            # direct single-propagator zero.
                            check(f"external_two_vertex_direct_source_pair_{number}", bool(direct_pairs))
                            proof = "external two-vertex Xi path and direct dotted-source propagator"
                    classes[proof] += 1
                    totals[source_name] += 1
                    boundaries = []
                    for selected in proper_cycles(lines):
                        selected_set = set(selected)
                        mix_edges = [i for i, line in enumerate(lines) if any(slot[0] == mix for slot in line)]
                        check(f"mixing_has_two_original_edges_{number}_{len(boundaries)}", len(mix_edges) == 2)
                        retained = sum(i in selected_set for i in mix_edges)
                        check(f"complete_mixing_cancellation_stays_on_one_side_{number}_{len(boundaries)}", retained in (0, 2))
                        vertices_inside = {slot[0] for i in selected for slot in lines[i]}
                        boundaries.append({"cycle_edges": selected, "mixing_inside": retained == 2,
                                           "original_vertices_inside": sorted(vertices_inside)})
                        cycles[source_name] += 1
                    family.append({"external_slots": external, "original_propagator_pairs": lines,
                                   "Xi_path_vertices": vertex_path, "path_vector_slots": vector_slots,
                                   "zero_tensor_class": proof, "all_proper_one_loop_cycles": boundaries})
                records.append({"source": source_name, "original_vertices": names, "graphs": family})

    # A one-loop bulk counterterm costs coupling degree two. At total
    # degree three it can only be quadratic; the nonlinear source cannot
    # enter this remaining graph. A finite/singular correction of the
    # rigid mixing itself is included independently.
    quadratic = {"gaugino": ("L", "L"), "vector": ("V", "V"),
                 "ghost": ("cb", "c"), "auxiliary": ("D", "D")}
    for source_name, source, source_order, output in source_cases:
        if source_order != 1:
            continue
        for name, field_pair in quadratic.items():
            rows = []
            for fields, external, lines in graphs([source, field_pair, ("cb", "L")], 2, loops=1):
                if sorted(fields[slot] for slot in external) != sorted(output):
                    continue
                rows.append({"external_slots": external, "original_propagator_pairs": lines})
            check(f"counterterm_remaining_species_{source_name}_{name}", bool(rows) == (name in ("gaugino", "ghost")))
            counterterm_records.append({"source": source_name, "counterterm": name, "graphs": rows})
        rows = []
        for fields, external, lines in graphs([source, ("cb", "L")], 2, loops=1):
            if sorted(fields[slot] for slot in external) == sorted(output):
                rows.append({"external_slots": external, "original_propagator_pairs": lines})
        check(f"split_rigid_mixing_remaining_graph_retained_{source_name}", bool(rows))
        counterterm_records.append({"source": source_name, "counterterm": "rigid mixing", "graphs": rows})

    # Complete original tensors of the endpoint classes. Both loop
    # momenta have arbitrary independent barred and hatted components.
    for n in (1, 3):
        hs = hats(n)
        size = hs[0].rows
        gamma = [sp.kronecker_product(v, sp.eye(size)) for v in CV.GAMMA]
        gamma += [sp.kronecker_product(CV.G5, v) for v in hs]
        charge = sp.kronecker_product(CV.C4, sp.eye(size))
        w = sp.Matrix(sp.symbols("state0:" + str(size)))
        xi = sp.kronecker_product(CV.XI4.T * CV.C4, w.T)
        dotted = sp.Matrix.hstack(*(sp.kronecker_product(sp.eye(4)[:, 2 + a], w) for a in range(2)))
        all_outputs = sp.Matrix.hstack(*(sp.kronecker_product(sp.eye(4)[:, a], w) for a in range(4)))
        k = sp.symbols("k0:" + str(4 + n))
        q = sp.symbols("q0:" + str(4 + n))
        empty = sp.zeros(4 * size)
        sk = sum((gamma[j] * k[j] for j in range(4 + n)), empty)
        sq = sum((gamma[j] * q[j] for j in range(4 + n)), empty)
        bk = sum((gamma[j] * k[j] for j in range(4)), empty)
        hk = sk - bk
        chirality = sp.kronecker_product(CV.G5, sp.eye(size))
        zero(f"direct_dotted_Xi_endpoint_{n}", xi * charge.inv() * dotted)
        zero(f"direct_source_pair_{n}", dotted.T * sk * charge.inv() * dotted)
        for label, kinetic in (("barred", bk), ("hatted", hk), ("hatted_axial", hk * chirality)):
            zero(f"counterterm_kinetic_or_split_mixing_endpoint_{n}_{label}",
                 xi * kinetic * sk * charge.inv() * dotted)
        for mu in range(4 + n):
            zero(f"one_vertex_dotted_Xi_endpoint_{n}_{mu}", xi * gamma[mu] * sk * charge.inv() * dotted)
            if mu >= 4:
                zero(f"external_hat_Xi_endpoint_{n}_{mu}", xi * gamma[mu] * all_outputs)
        for mu, nu in product(range(4), repeat=2):
            zero(f"two_barred_vertex_dotted_Xi_endpoint_{n}_{mu}_{nu}",
                 xi * gamma[mu] * sk * gamma[nu] * sq * charge.inv() * dotted)
        for mu in range(4):
            zero(f"separate_barred_vector_source_pair_{n}_{mu}",
                 dotted.T * sk * gamma[mu] * sq * charge.inv() * dotted)
        zero(f"paired_hat_vector_dotted_Xi_endpoint_{n}",
             sum((xi * gm * sk * gm * sq * charge.inv() * dotted for gm in gamma[4:]), sp.zeros(1, 2)))

    # Pole extraction cannot create a rank-three word from these repeated
    # vector labels. Expanding every possible contiguous inner segment
    # retains only rank-one terminal terms, independently of scalar poles.
    for word in (("m", "r", "m"), ("m", "m", "r"), ("r", "m", "m")):
        for first in range(4):
            for last in range(first, 4):
                terms = CLIFF.expand_word(word[first:last])
                for (metrics, blade), coefficient in terms.items():
                    sewn = {(metrics, blade): coefficient}
                    # Left multiplication is implemented literally by
                    # expanding the full outside-left word and multiplying
                    # its antisymmetric blades with the inner blade.
                    if word[:first]:
                        combined = {}
                        for (m1, b1), c1 in CLIFF.expand_word(word[:first]).items():
                            for (m2, b2), c2 in sewn.items():
                                for (m3, b3), c3 in CLIFF.multiply_blades(b1, b2).items():
                                    key = (CLIFF._metrics(m1 + m2 + m3), b3)
                                    combined[key] = combined.get(key, Fraction(0)) + c1 * c2 * c3
                        sewn = {key: value for key, value in combined.items() if value}
                    for index in word[last:]:
                        sewn = CLIFF.gamma_right(sewn, index)
                    check(f"proper_segment_keeps_only_rank_one_{word}_{first}_{last}_{metrics}_{blade}",
                          all(len(key[1]) == 1 for key, value in sewn.items() if value))

    return {"scope": "complete original two-loop g^3 field-output coloured gauge partner of the completed f barlambda^2 and barlambda^3 sources, with one rigid gauge-fixing mixing",
            "original_gauge_colour_rotations": "all three independent source-colour rotations satisfy each displayed zero separately",
            "source_field_strength_completion": "the original antifield cancels the barred fermion equation-of-motion term by an explicit antibracket; it is not deleted by an equation of motion",
            "literal_tree_field_variation": {"linear": str(field_linear), "nonlinear_colour_stripped": str(field_nonlinear)},
            "literal_tree_antifield_variation": {"linear": str(antifield_linear), "nonlinear_colour_stripped": str(antifield_nonlinear)},
            "output_momenta": "arbitrary independent barred external momenta; all internal hatted momenta and internal hatted vector indices retained",
            "original_graph_records": records, "graph_count": graph_number,
            "one_loop_counterterm_remainders": counterterm_records,
            "counterterm_remainder_graph_count": sum(len(row["graphs"]) for row in counterterm_records),
            "graphs_by_source": dict(totals), "proper_cycle_counts": dict(cycles), "zero_tensor_class_counts": dict(classes),
            "result": "every original bare partner graph is zero as a complete tensor before integration; every proper-cycle mixing cancellation and repeated-hat-word zero is preserved by open inner pole extraction",
            "not_claimed": ["all ordinary source/partner poles outside these specified field-output blocks", "physical current normalization", "full general Q2"],
            "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    value = certificate()
    path = Path(__file__).with_suffix(".json.gz")
    text = json.dumps(value, indent=2, sort_keys=True) + "\n"
    if args.check:
        assert gzip.decompress(path.read_bytes()).decode("utf-8") == text
    else:
        path.write_bytes(gzip.compress(text.encode("utf-8"), mtime=0))
    print(json.dumps({key: value[key] for key in ("graph_count", "graphs_by_source", "proper_cycle_counts", "zero_tensor_class_counts", "check_count", "all_checks_pass")}))
