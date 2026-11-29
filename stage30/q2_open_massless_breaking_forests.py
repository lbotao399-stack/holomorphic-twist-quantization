#!/usr/bin/env python3
"""Strict open inner residues sewn with exact massless outer bubbles.

Only the inner subgraph is Taylor-expanded for its UV pole.  The outer
denominators are retained, shifted and integrated at nonzero momentum.
No finite massive Taylor coefficient is imported.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
from itertools import product
import json
import math
from pathlib import Path
import sys
import time

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import q2_open_breaking_tensor as ORIGINAL
from q2_open_breaking_checks import canonical_colour
from q2_open_massless_breaking import FullNumerator

BASE = ORIGINAL.BASE
EPSILON = sp.Symbol("epsilon")
PARAMETER = sp.Symbol("x")


def double_factorial(value):
    return math.prod(range(value, 0, -2)) if value > 0 else 1


@lru_cache(None)
def exact_outer_bubble(powers, hats, first_shift, second_shift):
    """In units Gamma(eps) B(2-eps,2-eps) (P^2)^(-eps)."""
    differences = tuple(first_shift[i]-second_shift[i] for i in range(2))
    if differences == (0, 0):
        return ()
    assert differences in ((1, 0), (-1, 0), (0, 1), (0, -1)), differences
    scale = "p2" if differences[0] else "r2"
    means = tuple(-sp.Rational(second_shift[i])-PARAMETER*sp.Rational(differences[i])
                  for i in range(2))
    factors = [index for index, power in enumerate(powers) for _ in range(power)]
    assert len(factors)+2*hats <= 2
    candidates = []
    choices = [[(index, means[0]), (4+index, means[1])] for index in factors]
    for selected in product(*choices):
        value, external = sp.Integer(1), [0]*8
        for component, coefficient in selected:
            value *= coefficient
            external[component] += 1
        if value:
            candidates.append((hats, tuple(external), sp.expand(value)))
    if len(factors) == 2 and factors[0] == factors[1]:
        candidates.append((hats+1, (0,)*8, sp.Integer(1)))
    answer = defaultdict(lambda: sp.Integer(0))
    for pairs, external, polynomial in candidates:
        assert pairs in (0, 1)
        if pairs == 1:
            assert polynomial == 1 and not any(external)
            coefficient = 1/(2*(EPSILON-1))
            for component in range(4):
                degrees = [0]*8
                degrees[component+(0 if scale == "p2" else 4)] = 2
                answer[scale, tuple(degrees)] += coefficient
        else:
            beta_ratios = {0: 2*(3-2*EPSILON)/(1-EPSILON),
                           1: (3-2*EPSILON)/(1-EPSILON),
                           2: (2-EPSILON)/(1-EPSILON)}
            for (power,), coefficient in sp.Poly(polynomial, PARAMETER).terms():
                assert power in beta_ratios
                answer[scale, external] += coefficient*beta_ratios[power]
    return tuple((key, sp.factor(value)) for key, value in answer.items() if value)


def run(dots=(0, 0, 1), limit=None, check=False):
    started = time.monotonic()
    data, externals, tasks, census = ORIGINAL.screened_graphs(dots)
    basis = tuple(tuple(int(index == component) for index in range(4))
                  for component in range(4))*2
    engine = FullNumerator(basis, external_degree=4)
    accumulated = defaultdict(lambda: sp.Integer(0))
    records, counts = [], Counter()
    for number, (key, multiplicity, original_candidates) in enumerate(tasks[:limit]):
        family, multiset, source_index, indices, lines, assignments = key
        lines, assignment = list(lines), dict(assignments)
        terms = ORIGINAL.ORIGINAL.RUN.terms_for_key(data, key)
        graph_weight = Fraction(data["family_signs"][family]*multiplicity,
                                math.prod(math.factorial(multiset.count(index)) for index in set(multiset)))
        raw, loops = BASE.OLD.route(terms, lines, assignment, 2)
        canonical_momenta, classes, topology = BASE.OLD.theta_basis(lines, raw, 2, loops)
        momenta = {slot: (a, b, tuple([physical[0]]*4+[physical[1]]*4))
                   for slot, (a, b, physical) in canonical_momenta.items()}
        engine.E.set_lines(len(lines))
        answer = engine.numerator(terms, lines, assignment, momenta, externals)
        assert answer is not None
        wick_colour_sign, colour, line_pairs, branches = answer
        canonical_colour_key, colour_sign = canonical_colour(colour)
        assert colour_sign
        for name, substitution, inner_classes in BASE.OLD.scheme_maps(topology):
            if inner_classes is None:
                continue
            inner_lines = {i for i in range(len(lines)) if classes[i] in inner_classes}
            inner_vertices = {slot[0] for i in inner_lines for slot in line_pairs[i]}
            assert all(not term.mom_slots and not term.hat_mom for term in terms)
            superficial_degree = (4+sum(terms[line_pairs[i][0][0]].slots[line_pairs[i][0][1]].f == "L"
                                        for i in inner_lines)-2*len(inner_lines))
            assert superficial_degree <= 2
            outside = [i for i in range(len(lines)) if i not in inner_lines]
            counts["original_proper_boundaries"] += 1
            if len(outside) == 1:
                # A polynomial massless one-propagator tadpole is zero
                # after an unrestricted shift of its integration variable.
                counts["one_propagator_scaleless_cographs"] += 1
                records.append({"graph": number, "forest": name, "inner_lines": sorted(inner_lines),
                                "outer_lines": outside, "result": "scaleless original one-propagator cograph"})
                continue
            assert len(outside) in (2, 3)
            outer_degree = 2*len(outside)-2
            shifts = []
            for index in outside:
                first, second, physical = momenta[line_pairs[index][0]]
                a, b = substitution(first, second)
                assert a == 0 and b in (-1, 1)
                shifts.append((Fraction(physical[0], b), Fraction(physical[4], b)))
            denominator_list = []
            for index in sorted(inner_lines):
                first, second, physical = momenta[line_pairs[index][0]]
                a, b = substitution(first, second)
                if classes[index] == 1:
                    assert b == 0 and not any(physical)
                    scalar = BASE.denominator(None, (0, 0, (0,)*8), 1, False, basis,
                                              maximum_order=2, external_degree_limit=4,
                                              line_index=index, number_lines=len(lines))
                else:
                    assert a in (-1, 1)
                    scalar = BASE.denominator((a, 0), (0, b, physical), 0, True, basis,
                                              maximum_order=2, external_degree_limit=4,
                                              line_index=index, number_lines=len(lines))
                denominator_list.append(scalar)
            graph_result = defaultdict(lambda: sp.Integer(0))
            unintegrated = defaultdict(lambda: sp.Integer(0))
            for numerator, structure in branches:
                if not structure["target_capable"]:
                    continue
                current = BASE.substitute(numerator, name)
                inner_original_hats = sum(bool(substitution(*vector)[0])
                                          for node, vector, owner in structure["K"])
                remaining = len(denominator_list)
                for scalar in denominator_list:
                    remaining -= 1
                    def keep(key):
                        densities, powers, external, hats = key
                        if sum(external) > outer_degree or sum(powers[4:])+sum(external) > outer_degree:
                            return False
                        inner_degree = (sum(powers[:4])+inner_original_hats+sum(hats[::2])+4
                                        -2*(densities[0]+densities[1]+remaining))
                        return inner_degree >= 0
                    current = BASE.multiply_denominator(current, scalar, keep)
                    if not current.t:
                        break
                pair_cache = {}
                for (densities, powers, external, hats), tensor in current.t.items():
                    if any(power % 2 for power in powers[:4]):
                        continue
                    inner_bar = sum(powers[:4])//2
                    inner_bar_count = math.prod(double_factorial(power-1) for power in powers[:4])
                    if hats not in pair_cache:
                        attached = BASE.attach_denominator_hats(structure, hats, substitution)
                        pair_cache[hats] = engine.hat_pairs(attached, "ct", lambda a, b: (a, b),
                                                          inner_lines, inner_vertices)
                    for hat_powers, dimensions in pair_cache[hats].items():
                        inner_hat, outer_hat = hat_powers
                        inner_rank = inner_bar+inner_hat
                        # The mass-independent UV counterterm is the
                        # logarithmic radial term. Positive auxiliary
                        # mass powers are not physical massless CTs.
                        if densities[0]+densities[1] != inner_rank+2:
                            continue
                        if sum(powers[4:])+sum(external)+2*outer_hat != outer_degree:
                            continue
                        radial_residue = Fraction(1, 2**inner_rank*math.factorial(inner_rank+1))
                        for (internal_dimension, outer_dimension), coefficient in dimensions.items():
                            if internal_dimension:
                                # The explicit inner (-2epsilon) factor
                                # has no pole in the regular open basis.
                                continue
                            scalar = (-graph_weight*wick_colour_sign*colour_sign*coefficient
                                      *inner_bar_count*radial_residue)
                            if len(outside) == 3:
                                common = sp.Rational(scalar.numerator, scalar.denominator)*(-2*EPSILON)**outer_dimension
                                for row, column in product(range(4), repeat=2):
                                    value = (sp.Integer(int(tensor.real[row, column]))
                                             +sp.I*int(tensor.imaginary[row, column]))/tensor.denominator
                                    if value:
                                        unintegrated[tuple(powers[4:]), external, outer_hat, row, column] += common*value
                                continue
                            for (scale, extra), outer in exact_outer_bubble(tuple(powers[4:]), outer_hat,
                                                                           tuple(shifts[0]), tuple(shifts[1])):
                                degrees = tuple(a+b for a, b in zip(external, extra))
                                assert sum(degrees) == 2
                                common = (sp.Rational(scalar.numerator, scalar.denominator)
                                          *(-2*EPSILON)**outer_dimension*outer)
                                for row, column in product(range(4), repeat=2):
                                    value = (sp.Integer(int(tensor.real[row, column]))
                                             +sp.I*int(tensor.imaginary[row, column]))/tensor.denominator
                                    if value:
                                        graph_result[scale, degrees, row, column] += common*value
            unintegrated = {target: sp.factor(value) for target, value in unintegrated.items() if value}
            unintegrated = {target: value for target, value in unintegrated.items() if value}
            assert not unintegrated, ("nonzero original triangle cograph needs integration", number, name, unintegrated)
            if len(outside) == 3:
                counts["three_propagator_cographs_zero_in_stated_open_tensor_before_radial_integration"] += 1
            graph_result = {target: sp.factor(value) for target, value in graph_result.items() if value}
            for target, value in graph_result.items():
                accumulated[(canonical_colour_key,)+target] += value
            records.append({"graph": number, "original_graph_key": key, "forest": name,
                            "inner_lines": sorted(inner_lines), "inner_vertices": sorted(inner_vertices),
                            "original_inner_superficial_degree_bound": superficial_degree,
                            "contains_original_action_breaking_vertex": 1 in inner_vertices,
                            "outer_lines": outside, "outer_denominator_shifts_p_r":
                            [[str(value) for value in shift] for shift in shifts],
                            "massless_cograph_rows": [
                                {"scale": target[0], "external_component_powers": target[1],
                                 "row": target[2], "column": target[3], "coefficient": str(value)}
                                for target, value in sorted(graph_result.items(), key=lambda item: repr(item[0]))]})
            if len(outside) == 2:
                counts["two_propagator_massless_cographs"] += 1
        if (number+1) % 10 == 0 or number+1 == len(tasks) or limit is not None:
            print(json.dumps({"graph": number+1, "of": len(tasks), "elapsed_seconds":
                              round(time.monotonic()-started, 2)}), flush=True)
    result = {key: sp.factor(value) for key, value in accumulated.items()}
    result = {key: value for key, value in result.items() if value}
    report = {"schema": "stage30-original-open-massless-breaking-forests-v1",
              "source_dots": dots, "complete_graph_set": limit is None,
              "scope": "Original strict open inner UV residues, followed by exact massless nonexceptional outer bubbles. External momenta are barred. The inner radial residue is selected before outer sewing, and no finite massive Taylor coefficient is used. The three-propagator cographs vanish in the stated rank-three/open-two/open-one coefficient after the allowed outer hatted metric sewing, with all outer barred momenta still symbolic; their whole unrestricted inner tensor is not declared zero.",
              "common_factor": "exp(gammaE epsilon) Gamma(epsilon) Gamma(2-epsilon)^2/[epsilon Gamma(4-2epsilon)] times (mu^2/P^2)^epsilon/(16pi^2)^2; P^2 is p^2 or r^2 as recorded; original g^3 is outside",
              "inner_logarithmic_radial_residue": "1/[2^r (r+1)!], with total inner denominator power r+2; only zero explicit inner hatted-dimension power contributes to the strict-MS pole",
              "counts": dict(counts), "original_forest_records": records,
              "summed_massless_cographs": [
                  {"canonical_colour": key[0], "scale": key[1], "external_component_powers": key[2],
                   "row": key[3], "column": key[4], "all_epsilon_coefficient": str(value)}
                  for key, value in sorted(result.items(), key=lambda item: repr(item[0]))]}
    suffix = "_"+"".join(map(str, dots))+("_limited" if limit is not None else "")
    path = HERE/("q2_open_massless_breaking_forests"+suffix+".json.gz")
    encoded = (json.dumps(report, indent=2, sort_keys=True)+"\n").encode()
    if check:
        assert gzip.decompress(path.read_bytes()) == encoded, "massless proper-forest cographs changed"
    else:
        path.write_bytes(gzip.compress(encoded, mtime=0))
    print(json.dumps({"output": str(path), "counts": dict(counts), "summed_rows": len(result),
                      "elapsed_seconds": round(time.monotonic()-started, 2)}), flush=True)
    return report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dots", default="001")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    run(tuple(map(int, args.dots)), args.limit, args.check)


if __name__ == "__main__":
    main()
