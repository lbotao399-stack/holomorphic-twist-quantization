#!/usr/bin/env python3
"""Independent component-embedding and complete raw-sum reaggregation.

The polynomial records are evaluated at exact rational momenta and then
compared with the original two-vector routing. The latter never uses
the eight-variable routing proxy. No full source-forest result is claimed.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path

import sympy as sp

import high_rank_sum as SUM

HERE = Path(__file__).resolve().parent


def tuplify(value):
    return tuple(tuplify(item) for item in value) if isinstance(value, list) else value


def load_packet(dots):
    path = HERE / ("high_rank_sum_fbarlambda2_" + dots + "_polynomial.json")
    if path.exists():
        return json.loads(path.read_text())
    return json.loads(gzip.decompress(path.with_suffix(".json.gz").read_bytes()))


def flatten(rows, momenta=None):
    output = defaultdict(lambda: sp.S.Zero)
    for row in rows:
        degrees = tuple(row["external_degrees"])
        factor = sp.S.One
        if momenta is not None:
            assert len(degrees) == 8
            factor = sp.prod(sp.Rational(value) ** power
                             for vector, powers in zip(momenta, (degrees[:4], degrees[4:]))
                             for value, power in zip(vector, powers))
            degrees = (sum(degrees[:4]), sum(degrees[4:]))
        colour = json.dumps(row["colour"], separators=(",", ":"))
        for coefficient in row["coefficients"]:
            for first, values in enumerate(coefficient["tensor"]):
                for second, value in enumerate(values):
                    number = sp.sympify(value) * factor
                    if number:
                        key = (row["part"], colour, degrees, coefficient["epsilon_order"],
                               tuple(coefficient["scalar_monomial"]), first, second)
                        output[key] += number
    return {key: sp.expand(value) for key, value in output.items() if sp.expand(value) != 0}


def certificate():
    checks = {}
    summary = {}
    for dots in ("000", "001", "010", "011"):
        packet = load_packet(dots)
        raw = defaultdict(list)
        individually_nonzero = 0
        for graph in packet["original_graph_records"]:
            raw[graph["key"][0]].extend(graph["result"])
            individually_nonzero += len(flatten(graph["result"]))
        for family in ("Delta0", "E"):
            regenerated = flatten(raw[family])
            recorded = flatten(packet["raw_family_totals"].get(family, []))
            assert regenerated == recorded
            assert not regenerated
            checks[dots + "_" + family + "_reaggregated_zero"] = True
        assert individually_nonzero > 0
        checks[dots + "_nonzero_individual_graphs"] = True
        summary[dots] = {"individually_nonzero_scalar_entries": individually_nonzero,
                         "separate_raw_family_sum": {"Delta0": "0", "E": "0"}}

    packet = load_packet("001")
    graphs = packet["original_graph_records"]
    witness = next(graph for graph in graphs if tuplify(graph["key"]) == SUM.ORIGINAL.KEY)
    hat_breaking = next(graph for graph in graphs
                        if graph["key"][0] == "Delta0" and graph["key"][3][0] == 1
                        and flatten(graph["result"]))
    other = next(graph for graph in graphs
                 if graph is not witness and graph is not hat_breaking and flatten(graph["result"]))
    points = [((1, 2, -1, 3), (2, -1, 3, 2)),
              ((-2, 3, 1, 0), (1, 1, -3, 2)),
              ((Fraction(1, 2), Fraction(-2, 3), 2, -1),
               (Fraction(3, 2), 0, Fraction(1, 3), 2))]
    data = SUM.ORIGINAL.original_data("fbarlambda2", (0, 0, 1))
    external = [("L", 0, "C"), ("V", 1, "D")]
    comparisons = []
    for graph_number, graph in enumerate((witness, hat_breaking, other)):
        key = tuplify(graph["key"])
        family, multiset, source_index, indices, lines, assignment = key
        weight = Fraction(data["family_signs"][family] * graph["multiplicity"], 2)
        assert multiset == (0, 0)
        for point_number, point in enumerate(points):
            engine = SUM.RankThreeEngine(point, external_degree=3)
            direct = {}
            SUM.raw_evaluator(False)(engine, SUM.ORIGINAL.RUN.terms_for_key(data, key),
                                     list(lines), dict(assignment), external, weight, direct)
            numerical = flatten(SUM.BASE.encode(direct))
            polynomial = flatten(graph["result"], point)
            assert numerical == polynomial, (graph_number, point_number)
            assert numerical
            checks[f"graph{graph_number}_point{point_number}_all_entries"] = True
            comparisons.append({"graph_key": key,
                                "momenta": [[str(value) for value in vector] for vector in point],
                                "compared_nonzero_entries": len(numerical)})
    return {"scope": "complete reaggregation of all four raw local B3 families and independent exact component-routing checks",
            "proper_source_forests_included": False,
            "reaggregation": summary, "component_embedding_comparisons": comparisons,
            "all_checks_pass": True, "check_count": len(checks), "checks": checks}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    result = certificate()
    output = json.dumps(result, indent=2, sort_keys=True) + "\n"
    path = Path(__file__).with_suffix(".json")
    if arguments.check:
        assert path.read_text() == output
    else:
        path.write_text(output)
    print(json.dumps({"all_checks_pass": True, "check_count": result["check_count"]}, sort_keys=True))
