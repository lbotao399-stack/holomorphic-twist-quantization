#!/usr/bin/env python3
"""Check whether the raw cubic B3 cancellation precedes scalar integration.

The captured ledger is restricted to the complete mass-independent cubic
local Taylor coefficient selected by the original engine. It makes no
statement about other Taylor degrees, mass powers, or proper forests.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction
import gzip
import hashlib
import json
import math
from pathlib import Path
from types import FunctionType

import high_rank_sum as SUM

HERE = Path(__file__).resolve().parent


class CapturingEngine(SUM.RankThreeEngine):
    def int2(self, degree, powers, first, cross, second):
        self.last_integral = ("two", degree, tuple(powers), first, cross, second)
        return super().int2(degree, powers, first, cross, second)

    def int1(self, degree, first, second):
        self.last_integral = ("one", degree, first, second)
        return super().int1(degree, first, second)


def capturing_evaluator(engine):
    class DimensionProxy(SUM.OriginalProxy):
        def eps_pow(self, power, series):
            engine.last_dimension_power = power
            return SUM.BASE.OLD.eps_pow(power, series)

    captured = {}

    def capture(accumulator, tensor, series, factor):
        # Capturing takes place before using any coefficient of the
        # Laurent expansion. 'factor' has the Wick/colour/Gaussian
        # multiplicities, while the still-formal dimension power is
        # recorded independently.
        if factor and not tensor.is_zero:
            slot, ledger = captured.setdefault(id(accumulator), (accumulator, {}))
            identity = (engine.last_integral, engine.last_dimension_power)
            value = tensor * factor
            ledger[identity] = ledger[identity] + value if identity in ledger else value
        SUM.BASE.add_series(accumulator, tensor, series, factor)

    namespace = dict(SUM.BASE.evaluate.__globals__)
    namespace["OLD"] = DimensionProxy(True)
    namespace["add_series"] = capture
    return FunctionType(SUM.BASE.evaluate.__code__, namespace), captured


def run(dots, check=False):
    data, external, tasks, census = SUM.screened_graphs("fbarlambda2", dots, "LV")
    momenta = tuple(tuple(int(index == component) for index in range(4))
                    for component in range(4)) * 2
    engine = CapturingEngine(momenta, external_degree=3)
    evaluate, captured = capturing_evaluator(engine)
    total = {}
    individually_nonzero = 0
    graph_records = []
    for number, (key, multiplicity, candidates) in enumerate(tasks):
        captured.clear()
        family, multiset, source_index, indices, lines, assignment = key
        denominator = math.prod(math.factorial(multiset.count(index)) for index in set(multiset))
        weight = Fraction(data["family_signs"][family] * multiplicity, denominator)
        result = {}
        evaluate(engine, SUM.ORIGINAL.RUN.terms_for_key(data, key), list(lines), dict(assignment),
                 external, weight, result)
        graph_moments = []
        for group, colours in result.items():
            for colour, degrees in colours.items():
                for degree, slot in degrees.items():
                    if id(slot) not in captured:
                        continue
                    for identity, tensor in captured[id(slot)][1].items():
                        if tensor.is_zero:
                            continue
                        individually_nonzero += 1
                        target = (family, colour, degree, identity)
                        total[target] = total[target] + tensor if target in total else tensor
                        values = tensor.objects()
                        graph_moments.append({"moment_key": target,
                                              "complete_tensor": [[str(SUM.BASE.QQ_I.to_sympy(value)) for value in row]
                                                                  for row in values]})
        graph_records.append({"original_graph_key": key, "original_multiplicity": multiplicity,
                              "nonzero_moment_tensors": graph_moments})
        print(json.dumps({"graph": number + 1, "of": len(tasks)}, sort_keys=True), flush=True)
    nonzero = []
    for key, tensor in sorted(total.items(), key=lambda pair: str(pair[0])):
        if tensor.is_zero:
            continue
        values = tensor.objects()
        nonzero.append({"key": key,
                        "tensor": [[str(SUM.BASE.QQ_I.to_sympy(value)) for value in row]
                                   for row in values]})
    result = {"scope": "complete mass-independent total-momentum-degree-three local Taylor coefficient, before scalar integration",
              "source": "fbarlambda2", "source_dots": dots,
              "state_invariant": str(SUM.STATE),
              "proper_forests_included": False,
              "unrestricted_nonlocal_amplitude_claimed": False,
              "census": census,
              "individually_nonzero_graph_moment_tensors": individually_nonzero,
              "summed_moment_slots": len(total),
              "nonzero_summed_moment_slots": len(nonzero),
              "nonzero_sum": nonzero,
              "raw_cancellation_before_scalar_integration": not nonzero}
    complete = dict(result)
    complete["original_graph_moment_records"] = graph_records
    encoded = (json.dumps(complete, indent=2, sort_keys=True) + "\n").encode()
    audit_path = HERE / ("high_rank_sum_moments_" + "".join(map(str, dots)) + "_audit.json.gz")
    compressed = gzip.compress(encoded, mtime=0)
    if check:
        assert audit_path.read_bytes() == compressed
    else:
        audit_path.write_bytes(compressed)
    assert gzip.decompress(compressed) == encoded
    result["full_moment_audit"] = audit_path.name
    result["uncompressed_sha256"] = hashlib.sha256(encoded).hexdigest()
    result["compressed_sha256"] = hashlib.sha256(compressed).hexdigest()
    result["uncompressed_bytes"] = len(encoded)
    result["compressed_bytes"] = len(compressed)
    path = HERE / ("high_rank_sum_moments_" + "".join(map(str, dots)) + ".json")
    serialized = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if check:
        assert path.read_text() == serialized
    else:
        path.write_text(serialized)
    print(json.dumps({"output": str(path), "nonzero_summed_moment_slots": len(nonzero)}, sort_keys=True), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--dots", default="001")
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    run(tuple(map(int, arguments.dots)), arguments.check)
