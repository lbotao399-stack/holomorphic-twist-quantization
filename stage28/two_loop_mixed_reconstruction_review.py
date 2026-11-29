#!/usr/bin/env python3
"""Independent exact reconstruction and checkpoint aggregation of mixed Q2 graphs.

The primary coefficient recovery routine is never called.  Arithmetic is
implemented here as pairs of fractions, with independent Gaussian
elimination on every original tensor entry.  Literal colour transport is
also independently implemented before checking the complete checkpoint sum.
This is a graph-preparation review, not source/partner matching.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
import itertools
import json
from pathlib import Path

import sympy as sp

import two_loop_mixed_basis as BASIS
import two_loop_mixed_run as RUN

HERE = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Gaussian:
    real: Fraction = Fraction(0)
    imag: Fraction = Fraction(0)

    def __bool__(self):
        return bool(self.real or self.imag)

    def __add__(self, other):
        return Gaussian(self.real+other.real, self.imag+other.imag)

    def __neg__(self):
        return Gaussian(-self.real, -self.imag)

    def __sub__(self, other):
        return self+(-other)

    def __mul__(self, other):
        return Gaussian(self.real*other.real-self.imag*other.imag,
                        self.real*other.imag+self.imag*other.real)

    def inverse(self):
        norm = self.real*self.real+self.imag*self.imag
        assert norm, "singular Gaussian rational"
        return Gaussian(self.real/norm, -self.imag/norm)

    def expression(self):
        return sp.Rational(self.real.numerator, self.real.denominator)+sp.I*sp.Rational(
            self.imag.numerator, self.imag.denominator)


ZERO = Gaussian()
ONE = Gaussian(Fraction(1))


@lru_cache(maxsize=65536)
def rational(value):
    value = sp.expand(sp.sympify(value, locals={"I": sp.I}))
    assert not value.atoms(sp.Float), value
    real, imag = value.as_real_imag()
    assert real.is_Rational and imag.is_Rational, value
    return Gaussian(Fraction(int(real.p), int(real.q)),
                    Fraction(int(imag.p), int(imag.q)))


def frozen(value):
    return tuple(frozen(item) for item in value) if isinstance(value, list) else value


def coefficients(rows):
    """Sum all prepared or unprepared G/CT parts, without the primary decoder."""
    result = {}
    for row in rows:
        colour = frozen(row["colour"])
        degree = tuple(row["external_degrees"])
        for item in row["coefficients"]:
            assert len(item["tensor"]) == 4 and all(len(line) == 4 for line in item["tensor"])
            for a, b in itertools.product(range(4), repeat=2):
                value = rational(item["tensor"][a][b])
                if value:
                    key = colour, degree, item["epsilon_order"], tuple(item["scalar_monomial"]), a, b
                    result[key] = result.get(key, ZERO)+value
    return {key: value for key, value in result.items() if value}


def transport_colour(colour, permutation):
    """Only A/B are relabelled; F antisymmetry and dummy names are explicit."""
    renaming = {"A": ("A", "B")[permutation[0]],
                "B": ("A", "B")[permutation[1]]}
    triples, pairs = colour
    triples = [tuple(renaming.get(name, name) for name in triple) for triple in triples]
    pairs = tuple(sorted(tuple(sorted(renaming.get(name, name) for name in pair)) for pair in pairs))
    assert all(not name.startswith("x") for pair in pairs for name in pair), pairs
    dummies = sorted({name for triple in triples for name in triple if name.startswith("x")})
    candidates = []
    for names in itertools.permutations([f"x{i}" for i in range(len(dummies))]):
        substitution = dict(zip(dummies, names))
        sign, factors = 1, []
        for triple in triples:
            renamed = tuple(substitution.get(name, name) for name in triple)
            if len(set(renamed)) != 3:
                return None
            # Sorting a three-letter word: parity is counted directly
            # from inversions of its values, without the production helper.
            sign *= (-1)**sum(renamed[i] > renamed[j] for i in range(3) for j in range(i+1, 3))
            factors.append(tuple(sorted(renamed)))
        candidates.append((tuple(sorted(factors)), sign))
    best = min(factors for factors, sign in candidates)
    signs = {sign for factors, sign in candidates if factors == best}
    assert len(signs) == 1, ("a signed colour automorphism requires explicit zero", colour)
    return (best, pairs), signs.pop()


def solve_complete(matrix, target):
    """Independent exact Gauss-Jordan solve, checking every original row."""
    rows = [list(row)+[value] for row, value in zip(matrix, target)]
    count_columns = len(matrix[0])
    pivots = []
    next_row = 0
    for column in range(count_columns):
        pivot = next((row for row in range(next_row, len(rows)) if rows[row][column]), None)
        if pivot is None:
            continue
        rows[next_row], rows[pivot] = rows[pivot], rows[next_row]
        factor = rows[next_row][column].inverse()
        rows[next_row] = [factor*value for value in rows[next_row]]
        for row in range(len(rows)):
            if row != next_row and rows[row][column]:
                factor = rows[row][column]
                rows[row] = [a-factor*b for a, b in zip(rows[row], rows[next_row])]
        pivots.append(column)
        next_row += 1
    assert len(pivots) == count_columns, ("underdetermined", len(pivots), count_columns)
    assert all(any(row[:count_columns]) or not row[-1] for row in rows), "inconsistent full tensor"
    solution = [ZERO]*count_columns
    for row, column in enumerate(pivots):
        solution[column] = rows[row][-1]
    assert all(sum((a*b for a, b in zip(row, solution)), ZERO) == value
               for row, value in zip(matrix, target)), "unreconstructed original entry"
    return solution


def checkpoint_sum(document, checkpoint):
    checkpoint_bytes = checkpoint.read_bytes()
    if checkpoint.suffix == ".gz":
        checkpoint_bytes = gzip.decompress(checkpoint_bytes)
    lines = checkpoint_bytes.splitlines(keepends=True)
    assert all(line.endswith(b"\n") for line in lines), "checkpoint still being written"
    records = {}
    header = json.loads(lines[0])
    assert header["kind"] == "header"
    assert frozen(header["external_momenta"]) == BASIS.POINT
    assert header["source_dotted_indices"] == [0, 1]
    for filename, digest in header["scientific_source_hashes"].items():
        assert hashlib.sha256((HERE.parent/filename).read_bytes()).hexdigest() == digest, filename
    for line in lines[1:]:
        row = json.loads(line)
        assert row["kind"] == "completed_graph"
        key = row["source_dotted_index"], frozen(row["key"])
        record = row["multiplicity"], coefficients(row["result"])
        assert key not in records or records[key] == record
        records[key] = record
    assert len(records) == 872, len(records)
    independent = {}
    checks = Counter()
    for dotted in (0, 1):
        data = RUN.original_data(dotted)
        complete_tasks, original, _ = RUN.canonical_graphs(data)
        task_counts = dict(complete_tasks)
        actual_jobs = document["cases"][str(dotted)]["jobs"]
        assert len(actual_jobs) == len(task_counts) == 1616
        seen = set()
        orbit_members = Counter()
        for row in actual_jobs:
            key = (row["family"], tuple(row["action_multiset"]), row["source_term"],
                   tuple(row["action_terms"]), frozen(row["lines"]), frozen(row["external_assignment"]))
            assert key not in seen and task_counts[key] == row["original_contraction_multiplicity"]
            seen.add(key)
            if "exact_zero_reason" in row:
                assert RUN.zero_reason(data, key) == row["exact_zero_reason"]
                checks["literal_zero_graphs"] += 1
                continue
            assert RUN.zero_reason(data, key) is None
            representative = frozen(row["source_orbit_representative"])
            rep_count, rep_coefficients = records[dotted, representative]
            permutation = tuple(row["free_f_colour_permutation"])
            assert permutation in ((0, 1), (1, 0))
            ratio = Gaussian(Fraction(task_counts[key], rep_count))
            orbit_members[representative] += 1
            for entry, value in rep_coefficients.items():
                colour, degree, order, scalar, a, b = entry
                transported = transport_colour(colour, permutation)
                if transported is None:
                    continue
                target_colour, sign = transported
                target = dotted, row["family"], target_colour, degree, order, scalar, a, b
                independent[target] = independent.get(target, ZERO)+Gaussian(Fraction(sign))*ratio*value
                checks["transported_nonzero_scalar_entries"] += 1
            checks["transported_original_representatives"] += 1
        assert seen == set(task_counts)
        assert set(orbit_members.values()) == {2} and len(orbit_members) == 436
        assert sum(task_counts.values()) == sum(original.values()) == 9768
        checks["original_Wick_contractions"] += sum(task_counts.values())
    independent = {key: value for key, value in independent.items() if value}
    published = {}
    for dotted in (0, 1):
        for family, rows in document["cases"][str(dotted)]["families"].items():
            assert all(row["part"] == "prepared" for row in rows)
            for entry, value in coefficients(rows).items():
                published[dotted, family, *entry] = value
    assert independent == published, "independent complete checkpoint reaggregation differs"
    checks["full_checkpoint_sum_entries"] = len(published)
    return dict(checks), published


def review(document, raw, checkpoint, primary=None):
    assert document["complete"]
    assert document["physical_momentum_degree"] == 3
    assert document["all_original_external_entries"] == 32
    assert document["source_first_Delta0_sign"] == -1
    assert frozen(document["external_momenta"]) == BASIS.POINT
    aggregation, published = checkpoint_sum(document, checkpoint)
    checkpoint_bytes = checkpoint.read_bytes()
    if checkpoint.suffix == ".gz":
        checkpoint_bytes = gzip.decompress(checkpoint_bytes)

    # No vanishing block is inferred from one rational momentum point.
    # Replay the separate all-momentum original-tensor theorem first.
    import two_loop_mixed_chirality as CHIRALITY
    chirality = CHIRALITY.certificate()
    frozen_chirality = json.loads((HERE/"two_loop_mixed_chirality.json").read_text())
    assert json.loads(json.dumps(chirality)) == frozen_chirality, "global chirality theorem changed"
    assert chirality.get("all_checks", chirality.get("all_checks_pass", False))

    basis = BASIS.full_basis(*BASIS.POINT)
    assert len(basis) == 20
    assert [item["chirality"] for item in basis[:8]] == ["barred_barred"]*8
    tables = defaultdict(dict)
    for (dotted, family, colour, degree, order, scalar, a, b), value in published.items():
        assert sum(degree) == 3
        assert a >= 2 and b >= 2, "nonbarred data contradicts the separate global theorem"
        for group in (family, "total"):
            entry = (group, colour, order, scalar)
            tensor_key = degree[0], dotted, a, b
            tables[entry][tensor_key] = tables[entry].get(tensor_key, ZERO)+value
    matrix_by_degree = {}
    indices_by_degree = {}
    for degree in range(4):
        indices = [i for i in range(8) if basis[i]["p_degree"] == degree]
        indices_by_degree[degree] = indices
        matrix_by_degree[degree] = [
            [rational(basis[i]["tensor"][entry]) for i in indices]
            for entry in BASIS.ENTRIES]
    output = defaultdict(list)
    entry_checks = 0
    for (family, colour, order, scalar), values in sorted(tables.items(), key=lambda row: str(row[0])):
        if not any(values.values()):
            continue
        answer = [ZERO]*20
        for degree in range(4):
            target = [values.get((degree, *entry), ZERO) for entry in BASIS.ENTRIES]
            solved = solve_complete(matrix_by_degree[degree], target)
            for index, coefficient in zip(indices_by_degree[degree], solved):
                answer[index] = coefficient
            entry_checks += len(BASIS.ENTRIES)
        output[family].append({"colour": colour, "epsilon_order": order,
                               "scalar_monomial": scalar,
                               "all_twenty_coefficients": [str(value.expression()) for value in answer]})

    primary_comparisons = 0
    nonzero_witness_checks = 0
    if primary is not None:
        expected = json.loads(primary.read_text())
        def normal(rows):
            result = {}
            for row in rows:
                values = row.get("all_twenty_coefficients", row.get("all_eighteen_coefficients"))
                assert len(values) == 20
                key = frozen(row["colour"]), row["epsilon_order"], tuple(row["scalar_monomial"])
                result[key] = tuple(rational(value) for value in values)
            return result
        for family in ("E", "Delta0", "total"):
            actual, wanted = normal(output.get(family, [])), normal(expected["families"].get(family, []))
            assert actual == wanted, ("independent extraction disagrees", family)
            primary_comparisons += sum(len(values) for values in actual.values())
        witness = expected["nonzero_Lie_algebra_witness"]
        fixed_colours = witness["fixed_original_colours"]
        assert fixed_colours == {"A": 0, "B": 0, "E": 0, "C": 1, "D": 2}
        assert witness["adjoint_index_range"] == [0, 1, 2]
        assert witness["structure_constants"] == "F_abc = epsilon_abc with epsilon_012=1"

        def epsilon_three(values):
            if set(values) != {0, 1, 2}:
                return 0
            return (-1)**sum(values[i] > values[j] for i in range(3) for j in range(i+1, 3))

        @lru_cache(maxsize=None)
        def witness_colour(colour):
            triples, pairs = colour
            dummy = sorted({name for factor in triples+pairs for name in factor if name not in fixed_colours})
            value = 0
            for assignment in itertools.product(range(3), repeat=len(dummy)):
                labels = {**fixed_colours, **dict(zip(dummy, assignment))}
                term = 1
                for factor in triples:
                    term *= epsilon_three(tuple(labels[name] for name in factor))
                for first, second in pairs:
                    term *= int(labels[first] == labels[second])
                value += term
            return value

        # Start from the independently reaggregated raw matrices; this
        # check does not use the reconstructed momentum coefficients.
        direct_witness = {entry: ZERO for entry in BASIS.ENTRIES}
        for (dotted, family, colour, degree, order, scalar, a, b), value in published.items():
            if order == 0 and scalar == (0, 0):
                direct_witness[dotted, a, b] += Gaussian(Fraction(witness_colour(colour)))*value
        encoded_witness = witness["all_original_finite_tensor_entries"]
        assert encoded_witness["shape"] == [2, 4, 4]
        wanted_witness = {entry: ZERO for entry in BASIS.ENTRIES}
        for dotted, a, b, value in encoded_witness["entries"]:
            wanted_witness[dotted, a, b] = rational(value)
        for entry in BASIS.ENTRIES:
            assert direct_witness[entry] == wanted_witness[entry], ("Lie algebra witness", entry)
            nonzero_witness_checks += 1
        assert direct_witness[0, 2, 2] == Gaussian(Fraction(5, 24))

    # These compare the complete momentum polynomials, not values at the
    # recovery fixture. Exchange p/v and the two ordered fermion factors
    # in the explicit eight barred covariants, keeping every free colour.
    source_exchange_checks = fermion_exchange_checks = 0
    choices = BASIS.BARRED_CHOICES
    momentum_swap = {"p": "v", "v": "p"}
    for family, rows in output.items():
        table = {(frozen(row["colour"]), row["epsilon_order"], tuple(row["scalar_monomial"])):
                 tuple(rational(value) for value in row["all_twenty_coefficients"])
                 for row in rows}
        for (colour, order, scalar), values in table.items():
            target, sign = transport_colour(colour, (1, 0))
            expected = tuple(Gaussian(Fraction(sign))*value for value in values)
            assert table.get((target, order, scalar), (ZERO,)*20) == expected
            source_exchange_checks += 20
            exchanged_colour = tuple(tuple(tuple({"C": "D", "D": "C"}.get(name, name)
                                                for name in factor) for factor in group)
                                      for group in colour)
            target, sign = transport_colour(exchanged_colour, (0, 1))
            expected = [ZERO]*20
            for index, choice in enumerate(choices):
                exchanged = (momentum_swap[choice[0]], momentum_swap[choice[2]], momentum_swap[choice[1]])
                expected[choices.index(exchanged)] = -Gaussian(Fraction(sign))*values[index]
            assert table.get((target, order, scalar), (ZERO,)*20) == tuple(expected)
            fermion_exchange_checks += 20
    return {
        "scope": "Independent exact checkpoint aggregation and complete physical tensor reconstruction of the prepared mixed graph sum; physical source/partner identification is separate",
        "input_uncompressed_sha256": hashlib.sha256(raw).hexdigest(),
        "checkpoint_artifact": checkpoint.name,
        "checkpoint_uncompressed_sha256": hashlib.sha256(checkpoint_bytes).hexdigest(),
        "primary_coefficients_sha256": None if primary is None else hashlib.sha256(primary.read_bytes()).hexdigest(),
        "all_original_spinor_entries": 32,
        "basis_covariants": 20,
        "globally_zero_undotted_covariants": 12,
        "conditional_recovery_justification": "Replayed complete original-graph all-momentum chirality theorem, including constant-to-constant paths and the full rank-three cross-chain exclusion. No fixture zero is used to establish chirality.",
        "arithmetic": "independent pairs of Python fractions; no production tensor arithmetic or primary recovery solver",
        "checkpoint_reaggregation": aggregation,
        "all_four_momentum_bidegrees_separate": True,
        "all_colour_labels_retained": True,
        "full_original_entry_checks": entry_checks,
        "primary_coefficient_comparisons": primary_comparisons,
        "nonzero_Lie_algebra_witness_checks": nonzero_witness_checks,
        "all_momentum_source_factor_exchange_checks": source_exchange_checks,
        "all_momentum_ordered_fermion_exchange_checks": fermion_exchange_checks,
        "families": dict(output),
        "all_checks_pass": True,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=HERE/"two_loop_mixed_all.json.gz")
    parser.add_argument("--checkpoint", type=Path,
                        default=HERE/"two_loop_mixed_reconstruction_review_graphs.jsonl.gz")
    parser.add_argument("--primary", type=Path, default=HERE/"two_loop_mixed_coefficients.json")
    parser.add_argument("--check", action="store_true")
    options = parser.parse_args()
    compressed = options.input.read_bytes()
    raw = gzip.decompress(compressed) if options.input.suffix == ".gz" else compressed
    result = review(json.loads(raw), raw, options.checkpoint, options.primary)
    text = json.dumps(result, indent=2, sort_keys=True)+"\n"
    destination = Path(__file__).with_suffix(".json")
    if options.check:
        assert destination.read_text() == text, "independent mixed review changed"
    else:
        destination.write_text(text)
    print(json.dumps({key: result[key] for key in (
        "all_checks_pass", "full_original_entry_checks", "primary_coefficient_comparisons",
        "checkpoint_reaggregation")}, sort_keys=True))


if __name__ == "__main__":
    main()

