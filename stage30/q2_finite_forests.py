#!/usr/bin/env python3
"""Calculate finite internal-dimension source tails for both cubic words.

The original open-inner expansion and full external-momentum polynomials
are reused.  This run selects precisely epsilon degree zero caused by a
closed INTERNAL hatted metric component.  It does not silently replace
strict minimal subtraction by this larger source prescription.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
import json
import math
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage29"))
import high_rank_forests as F
import high_rank_gaugino as G


def run(source, dots, limit=None, check=False):
    started = time.monotonic()
    if source == "fbarlambda2":
        boundary = F.BOUNDARY.certificate()
        assert boundary["all_checks_pass"]
        data, external, tasks, census = F.SUM.screened_graphs(source, dots, "LV")
        degree = 3
    else:
        assert source == "barlambda3"
        boundary = G.boundary_audit()
        assert not boundary["boundary_issues"]
        data, external, tasks, census = G.screened_graphs(dots)
        degree = 2
    momenta = tuple(tuple(int(i == j) for i in range(4)) for j in range(4)) * 2
    engine = F.ForestEngine(momenta, external_degree=degree)
    evaluate, captures = F.forest_evaluator(True, False, "finite_internal_only")
    totals, moment_totals, records = {}, {}, []
    for number, (key, multiplicity, candidates) in enumerate(tasks[:limit]):
        family, multiset, source_index, indices, lines, assignment = key
        denominator = math.prod(math.factorial(multiset.count(index)) for index in set(multiset))
        weight = Fraction(data["family_signs"][family] * multiplicity, denominator)
        result = {}
        captures.clear()
        evaluate(engine, F.SUM.ORIGINAL.RUN.terms_for_key(data, key), list(lines),
                 dict(assignment), external, weight, result)
        F.BASE.merge(totals.setdefault(family, {}), result)
        rows = F.BASE.encode(result)
        moments = []
        for group, colours in result.items():
            for colour, degrees in colours.items():
                for external_degree, slot in degrees.items():
                    if id(slot) not in captures:
                        continue
                    for identity, tensor in captures[id(slot)][1].items():
                        if tensor.is_zero:
                            continue
                        target = (family, group, colour, external_degree, identity)
                        moment_totals[target] = moment_totals[target] + tensor if target in moment_totals else tensor
                        moments.append({"moment_key": target,
                            "complete_tensor": [[str(F.BASE.QQ_I.to_sympy(v)) for v in row]
                                                for row in tensor.objects()]})
        records.append({"original_graph_key": key, "original_multiplicity": multiplicity,
                        "hatted_branch_capacity": candidates, "result": rows,
                        "nonzero_finite_inner_outer_moments": moments})
        print(json.dumps({"source": source, "dots": dots, "graph": number + 1,
                          "of": len(tasks), "nonzero_rows": F.nonzero_rows(rows),
                          "finite_moments": len(moments),
                          "seconds": round(time.monotonic() - started, 3)}), flush=True)
    family_totals = {family: F.BASE.encode(rows) for family, rows in totals.items()}
    nonzero = []
    parts = Counter()
    for key, tensor in sorted(moment_totals.items(), key=lambda item: str(item[0])):
        parts[key[0] + ":" + key[1]] += 1
        if not tensor.is_zero:
            nonzero.append({"moment_key": key,
                "complete_tensor": [[str(F.BASE.QQ_I.to_sympy(v)) for v in row]
                                    for row in tensor.objects()]})
    result = {"source": source, "source_dots": dots, "external_momentum_degree": degree,
        "all_eight_barred_momenta_symbolic": True, "complete_graph_set": limit is None,
        "prescription": "finite epsilon-degree-zero internal-dimension tails only",
        "state_invariant_retained": str(F.SUM.STATE),
        "physical_current_matching_claimed": False,
        "census": census, "original_graph_records": records,
        "family_totals": family_totals,
        "nonzero_family_rows": {family: F.nonzero_rows(rows) for family, rows in family_totals.items()},
        "summed_outer_moment_slots": len(moment_totals),
        "outer_moment_slots_by_family_and_subgraph": dict(parts),
        "individually_nonzero_outer_moment_tensors": sum(len(row["nonzero_finite_inner_outer_moments"]) for row in records),
        "nonzero_summed_outer_moments": nonzero,
        "cancellation_before_outer_scalar_integration": not nonzero,
        "statistics": dict(engine.statistics)}
    name = "q2_finite_forests_" + source + "_" + "".join(map(str, dots))
    if limit is not None:
        name += "_limited"
    destination = HERE / (name + ".json.gz")
    encoded = (json.dumps(result, indent=2, sort_keys=True) + "\n").encode()
    compressed = gzip.compress(encoded, mtime=0)
    if check:
        assert destination.read_bytes() == compressed
    else:
        destination.write_bytes(compressed)
    print(json.dumps({"destination": str(destination),
        "uncompressed_sha256": hashlib.sha256(encoded).hexdigest(),
        "nonzero_family_rows": result["nonzero_family_rows"],
        "individual_finite_moments": result["individually_nonzero_outer_moment_tensors"],
        "nonzero_total_moments": len(nonzero),
        "seconds": round(time.monotonic() - started, 3)}), flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", choices=("fbarlambda2", "barlambda3"), required=True)
    parser.add_argument("--dots", default="001")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    run(args.source, tuple(map(int, args.dots)), args.limit, args.check)
