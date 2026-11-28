#!/usr/bin/env python3
"""Independent one-loop regression for the new full-output two-loop engine.

All original ff -> Lambda,V contractions at g^2 are regenerated with the
new denominator/Clifford/Laurent pipeline.  They are compared against the
frozen independent Feynman-simplex calculation, at a full non-null exact
momentum point and separately in each external momentum degree.  No colour
trace, external polarization, equation of motion or two-component tensor
replacement is applied.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path
import sys
import time

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import two_loop_exact_engine as engine
import derivative_q1 as frozen

POINT = ((1, 2, -1, 3), (2, -1, 3, 2))
EXTERNALS = [("L", 0, "C"), ("V", 1, "D")]


def actual_graphs(source, pinned, pool):
    for number in range(3):
        for multiset in itertools.combinations_with_replacement(range(len(pool)), number):
            vertices = [*pinned, *(pool[index] for index in multiset)]
            coupling = sum(vertex.order for vertex in vertices)
            weight = Fraction(1, math.prod(math.factorial(multiset.count(index)) for index in set(multiset)))
            for source_index, source_term in enumerate(source.terms):
                if source_term.order+coupling != 2:
                    continue
                for ordinary_terms in itertools.product(*(vertex.terms for vertex in vertices)):
                    terms = [source_term, *ordinary_terms]
                    for lines, assignments in engine.OLD.contractions(terms, EXTERNALS, 1):
                        yield terms, lines, assignments, weight, {
                            "source_index": source_index,
                            "vertices": [vertex.name for vertex in vertices],
                        }


def expected_coefficients(part):
    # The independent raw calculation retains every external momentum
    # component symbolically and integrates the exact full simplex.
    data = frozen.load_raw("f_f_LV_g2")
    polynomial = frozen.evaluate_words(data, dimensional_power=1, part=part)
    variables = sp.symbols("p0:8")
    coordinates = sum(POINT, ())
    answer = {}
    for (colour, indices), expression in polynomial.items():
        for powers, coefficient in sp.Poly(expression, *variables).terms():
            degree = (sum(powers[:4]), sum(powers[4:]))
            key = (colour, degree, indices)
            value = coefficient*sp.prod(sp.Integer(q)**power for q, power in zip(coordinates, powers))
            answer[key] = answer.get(key, sp.Integer(0))+value
    return {key: sp.expand(value) for key, value in answer.items() if sp.expand(value) != 0}


def run():
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        if not condition:
            raise AssertionError(name)

    vertices = engine.EXACT.FV
    product = vertices.exact_product
    left, right = vertices.f_part("A"), vertices.f_part("B")
    source = engine.B.Vertex("E_ff", product(vertices.E_f("A"), right, "E").terms
                             + product(left, vertices.E_f("B"), "E").terms, 0)
    ordinary_source = product(left, right, "O_ff")
    _, delta = engine.EXACT.EX.exact_vertices()
    pool = engine.original_data()["pool"]
    families = {"E": (source, ()), "Delta0": (ordinary_source, (delta,))}
    result = {}
    counts = {}
    statistics = {}
    expected_rows = {}
    expected_nonzero_total = 0
    imported_engine_hash = hashlib.sha256(Path(engine.__file__).read_bytes()).hexdigest()
    for part, (insertion, pinned) in families.items():
        calculator = engine.ExactTwoLoop(POINT, external_degree=2, maximum_order=2)
        output = {}
        count = 0
        start = time.monotonic()
        for terms, lines, assignments, weight, metadata in actual_graphs(insertion, pinned, pool):
            engine.evaluate(calculator, terms, lines, assignments, EXTERNALS, weight, output)
            count += 1
            if count % 100 == 0:
                print(f"{part}: {count} original contractions, {time.monotonic()-start:.1f}s", flush=True)
        print(f"{part}: {count} original contractions complete", flush=True)
        counts[part] = count
        statistics[part] = dict(sorted(calculator.statistics.items()))
        result[part] = engine.encode(output)
        check(f"{part}_only_one_loop_scalar_group", set(output) <= {"L1"})

        expected = expected_coefficients(part)
        expected_nonzero_total += len(expected)
        colours = set(output.get("L1", {})) | {key[0] for key in expected}
        expected_rows[part] = []
        for colour_index, colour in enumerate(sorted(colours, key=repr)):
            actual_by_degree = output.get("L1", {}).get(colour, {})
            for degree in ((0, 2), (1, 1), (2, 0)):
                actual_series = actual_by_degree.get(degree, {})
                keys = set(actual_series) | {(0, (0, 0))}
                target_matrix = [[str(expected.get((colour, degree, (a, mu)), 0))
                                  for mu in range(4)] for a in range(4)]
                expected_rows[part].append({"colour": colour, "external_degrees": degree,
                                           "finite_tensor": target_matrix})
                for series_key in sorted(keys):
                    tensor = actual_series.get(series_key)
                    for spinor, vector in itertools.product(range(4), repeat=2):
                        actual = (engine.QQ_I.to_sympy(tensor[spinor, vector])
                                  if tensor is not None else sp.Integer(0))
                        target = (expected.get((colour, degree, (spinor, vector)), sp.Integer(0))
                                  if series_key == (0, (0, 0)) else sp.Integer(0))
                        name = f"{part}_colour{colour_index}_degree{degree}_Laurent{series_key}_{spinor}_{vector}"
                        check(name, sp.expand(actual-target) == 0)
        check(f"{part}_external_degree_retained", all(
            sum(degree) == 2 for degrees in output.get("L1", {}).values() for degree in degrees))
    check("nonzero_frozen_target_not_vacuous", expected_nonzero_total > 0)
    check("every_external_momentum_coordinate_nonzero", all(value != 0 for momentum in POINT for value in momentum))
    check("external_momenta_not_null", all(sum(value*value for value in momentum) > 0 for momentum in POINT))
    check("external_momenta_not_orthogonal", sum(a*b for a, b in zip(*POINT)) != 0)
    return {
        "scope": "One-loop original ff -> Lambda,V g^2 regression of the full-output exact two-loop engine, independently compared to frozen full-simplex tensors; not a full two-loop amplitude",
        "external_momenta": POINT,
        "external_axes": ["all four original Majorana entries", "all four vector entries"],
        "external_momentum_degrees_compared_separately": [[0, 2], [1, 1], [2, 0]],
        "coefficient_unit": "g^2/(16*pi^2)",
        "new_engine_source_sha256_at_run": imported_engine_hash,
        "original_Wick_engine_source_sha256": engine.SOURCE_HASH,
        "frozen_source_sha256": hashlib.sha256((HERE/"derivative_raw_f_f_LV_g2.json").read_bytes()).hexdigest(),
        "independence": "Original vertices and Wick conventions are shared. The new denominator Taylor, full metric/Clifford cycles and Laurent integration are compared against the separately frozen full Feynman-simplex calculation, with all colours and tensor entries retained.",
        "contraction_counts": counts,
        "statistics": statistics,
        "complete_new_engine_Laurent_tensors": result,
        "complete_frozen_finite_tensors": expected_rows,
        "unlisted_colour_tensors": "zero",
        "all_poles_and_scale_logarithms_cancel_in_each_unreduced_colour": True,
        "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    options = parser.parse_args()
    data = run()
    content = json.dumps(data, indent=2)+"\n"
    destination = Path(__file__).with_suffix(".json")
    if options.check:
        assert destination.read_text() == content, "certificate changed"
    else:
        destination.write_text(content)
    print(json.dumps({"check_count": data["check_count"], "all_checks_pass": data["all_checks_pass"],
                      "contraction_counts": data["contraction_counts"]}, indent=2))
