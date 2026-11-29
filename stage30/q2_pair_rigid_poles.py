#!/usr/bin/env python3
"""Complete rigid-degree-one g^2 ordinary barred-gaugino pair poles.

The original graph census includes gauge antifields, the auxiliary
supersymmetry antifield, ordinary ghosts, and the rigid gauge-fixing
mixing. Every surviving graph has an explicitly verified zero endpoint.
"""
from __future__ import annotations

import argparse
from collections import Counter
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage28"))
sys.path.insert(0, str(ROOT / "stage25"))
from chiral_mixed_source_matching import ACTION, graphs
from chiral_open_selfenergy import hats
import conventions as CV


def certificate():
    checks, records = {}, []
    classes, output_counts = Counter(), Counter()

    def check(name, truth):
        checks[name] = bool(truth)
        assert truth, name

    def zero(name, matrix):
        check(name, matrix.applyfunc(sp.expand) == sp.zeros(matrix.rows, matrix.cols))

    graph_number = 0
    for length in range(3):
        for indices in combinations_with_replacement(range(len(ACTION)), length):
            action = [ACTION[i] for i in indices]
            if sum(v[2] for v in action) != 2:
                continue
            for mixing in (0, 1):
                if sum(v[3] for v in action) + mixing != 1:
                    continue
                vertices = [("L", "L")] + [v[1] for v in action] + ([("cb", "L")] if mixing else [])
                names = ["source"] + [v[0] for v in action] + (["mixing"] if mixing else [])
                family = []
                for fields, external, lines in graphs(vertices, 2):
                    graph_number += 1
                    partner = {a: b for a, b in lines}
                    partner.update({b: a for a, b in lines})
                    check(f"source_fully_internal_{graph_number}", all(slot[0] != 0 for slot in external))
                    if mixing:
                        slot = (len(vertices) - 1, 1)
                        first = partner[slot]
                        if first[0] == 0:
                            proof = "full mixing inverse propagator meets original dotted source"
                        else:
                            check(f"mixing_only_one_original_gaugino_vertex_{graph_number}", names[first[0]] == "gg")
                            other = next((first[0], j) for j, field in enumerate(vertices[first[0]])
                                         if field == "L" and j != first[1])
                            check(f"mixing_vertex_other_fermion_meets_source_{graph_number}", partner[other][0] == 0)
                            proof = "cancelled mixing followed by gamma_M slash(k) dotted-source row"
                    else:
                        rigid = [i + 1 for i, vertex in enumerate(action) if vertex[3]]
                        check(f"unique_rigid_action_vertex_{graph_number}", len(rigid) == 1)
                        vertex = rigid[0]
                        check(f"only_auxiliary_supersymmetry_antifield_survives_{graph_number}",
                              names[vertex] == "D_antifield_supersymmetry")
                        slot = next((vertex, j) for j, field in enumerate(vertices[vertex]) if field == "L")
                        check(f"auxiliary_rigid_fermion_meets_source_{graph_number}", partner[slot][0] == 0)
                        proof = "original auxiliary supersymmetry gamma_M slash(k) dotted-source row"
                    classes[proof] += 1
                    output = ",".join(sorted(fields[slot] for slot in external))
                    output_counts[output] += 1
                    family.append({"external_slots": external, "external_fields": output,
                                   "original_propagator_pairs": lines, "zero_endpoint": proof})
                records.append({"original_vertices": names, "coupling_degree": 2,
                                "rigid_degree": 1, "graphs": family})

    # Free antifield vertices contain at most one propagating endpoint.
    # Keeping their antifield external therefore gives a bridge. The
    # nonminimal B-antifield has no selected-rigid-ghost interaction.
    check("no_B_antifield_action_vertex", not any("AF_B" in v[1] for v in ACTION))
    for field in ("V", "L", "D", "c", "cb"):
        for vertex in ACTION:
            found = list(graphs([("L", "L"), ("AF_free", field), vertex[1]], 2))
            check("free_antifield_bridge_" + field + "_" + vertex[0], not found)

    for hat_count in (1, 3):
        hs = hats(hat_count)
        size = hs[0].rows
        gamma = [sp.kronecker_product(v, sp.eye(size)) for v in CV.GAMMA]
        gamma += [sp.kronecker_product(CV.G5, v) for v in hs]
        charge = sp.kronecker_product(CV.C4, sp.eye(size))
        w = sp.Matrix(sp.symbols("state0:" + str(size)))
        xi_row = sp.kronecker_product(CV.XI4.T * CV.C4, w.T)
        endpoints = sp.Matrix.hstack(*(sp.kronecker_product(sp.eye(4)[:, 2 + a], w) for a in range(2)))
        k = sp.symbols("k0:" + str(4 + hat_count))
        full = sum((gamma[mu] * k[mu] for mu in range(len(gamma))), sp.zeros(4 * size))
        zero(f"full_inverse_propagator_{hat_count}", full * full + sum(v * v for v in k) * sp.eye(4 * size))
        zero(f"mixing_cancelled_dotted_endpoint_{hat_count}", xi_row * charge.inv() * endpoints)
        for mu in range(len(gamma)):
            zero(f"complete_gamma_propagator_endpoint_{hat_count}_{mu}",
                 xi_row * gamma[mu] * full * charge.inv() * endpoints)
    return {"scope": "all original one-loop g^2 rigid-degree-one ordinary source amplitudes for barlambda^A_dota barlambda^B_dotb with two external original fields/antifields",
            "all_hatted_external_momenta_retained": True,
            "all_original_source_dotted_indices_retained": True,
            "all_open_output_indices_retained": True,
            "source_endpoint": "arbitrary commuting hatted state; only exact rank-one transpose identity used",
            "vertex_families": records, "graph_count": graph_number,
            "zero_endpoint_counts": dict(classes), "output_counts": dict(output_counts),
            "result": "complete meromorphic amplitudes zero before integration, hence poles and finite terms zero",
            "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    value = certificate()
    path = Path(__file__).with_suffix(".json")
    text = json.dumps(value, indent=2, sort_keys=True) + "\n"
    if args.check:
        assert path.read_text() == text
    else:
        path.write_text(text)
    print(json.dumps({key: value[key] for key in ("graph_count", "zero_endpoint_counts", "output_counts", "check_count", "all_checks_pass")}))
