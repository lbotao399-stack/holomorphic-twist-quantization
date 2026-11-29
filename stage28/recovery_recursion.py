#!/usr/bin/env python3
"""All-order ordered local source matching and BMHV coefficient requirements.

The maps in this executable algebra are endomorphisms of one common local
operator space. They are NOT unrestricted ordinary 1PI insertion maps,
which have a generally nonlocal codomain. See recovery.md for the required
local reconstruction in the actual ordinary-insertion Ward recursion.
An absent input order is an error, never an inferred zero. The certificate
checks noncommuting local source mixing and a square-zero example; it does
not certify diagram completeness or an uncomputed physical amplitude.
"""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import sympy as sp


def _add(out, word, value):
    out[word] += value
    if not out[word]:
        del out[word]


def add(left, right, scale=1):
    out = defaultdict(Fraction, left)
    for word, value in right.items():
        _add(out, word, scale * value)
    return dict(out)


def multiply(left, right):
    out = defaultdict(Fraction)
    for a, x in left.items():
        for b, y in right.items():
            _add(out, a + b, x * y)
    return dict(out)


def compositions(total):
    """Every ordered composition, including the empty composition of zero."""
    if total == 0:
        yield ()
    else:
        for first in range(1, total + 1):
            for tail in compositions(total - first):
                yield (first,) + tail


def closed_recovery(order):
    """Coefficient of R^{-1} D R without commuting any operators."""
    out = defaultdict(Fraction)
    for inverse_order in range(order + 1):
        for left in compositions(inverse_order):
            for differential_order in range(order - inverse_order + 1):
                source_order = order - inverse_order - differential_order
                word = tuple(f"R{k}" for k in left) + (f"D{differential_order}",)
                if source_order:
                    word += (f"R{source_order}",)
                _add(out, word, Fraction((-1) ** len(left)))
    return dict(out)


def triangular_recovery(maximum):
    """Independently solve D R = R s coefficient by coefficient."""
    recovered = []
    for order in range(maximum + 1):
        answer = {}
        for j in range(order + 1):
            word = (f"D{j}",) + ((f"R{order-j}",) if order != j else ())
            answer = add(answer, {word: Fraction(1)})
        for j in range(1, order + 1):
            answer = add(answer, multiply({(f"R{j}",): Fraction(1)}, recovered[order-j]), -1)
        recovered.append(answer)
    return recovered


def recover_matrices(ordinary_source, effective_differential, maximum):
    """Local endomorphisms only; all input orders must be supplied.

    Parameter names reflect the triangular algebra; a raw nonlocal 1PI
    insertion map is not an admissible matrix input to this function.
    """
    if maximum < 0:
        raise ValueError("negative loop order")
    needed = set(range(maximum + 1))
    if set(ordinary_source) & needed != needed:
        raise ValueError("Missing ordinary source amplitudes")
    if set(effective_differential) & needed != needed:
        raise ValueError("Missing effective Ward amplitudes")
    size = ordinary_source[0].rows
    if ordinary_source[0] != sp.eye(size):
        raise ValueError("The zeroth source insertion must be the identity")
    for entry in list(ordinary_source.values()) + list(effective_differential.values()):
        if entry.shape != (size, size):
            raise ValueError("Input spaces are inconsistent")
        if any(x.has(sp.Float) for x in entry):
            raise ValueError("Floating-point amplitudes are not exact inputs")
    out = {}
    for order in range(maximum + 1):
        answer = sp.zeros(size)
        for j in range(order + 1):
            answer += effective_differential[j] * ordinary_source[order-j]
        for j in range(1, order + 1):
            answer -= ordinary_source[j] * out[order-j]
        out[order] = answer.applyfunc(sp.expand)
    return out


def coefficient_requirements(loop_order):
    """List all bulk and source degrees before any regulator simplification.

    'loop' is the remaining Feynman loop count. Counterterm degrees consume
    powers of hbar. Bulk finite pieces have the same formal degree as poles.
    The one-particle-irreducible action principle uses Delta at most once,
    but Delta itself includes all ordered pairs of bulk action coefficients.
    """
    if loop_order < 0:
        raise ValueError("negative loop order")
    source_vertex = []
    breaking = []
    for action_degree in range(loop_order + 1):
        for source_degree in range(loop_order - action_degree + 1):
            source_vertex.append({
                "action_degree": action_degree,
                "source_counterterm_degree": source_degree,
                "remaining_graph_degree": loop_order-action_degree-source_degree,
            })
    for left in range(loop_order + 1):
        for right in range(loop_order - left + 1):
            for source_degree in range(loop_order-left-right+1):
                breaking.append({
                    "first_bulk_action_degree": left,
                    "second_bulk_action_degree": right,
                    "source_counterterm_degree": source_degree,
                    "remaining_graph_degree": loop_order-left-right-source_degree,
                    "coefficient": "1/2",
                })
    return {"loop_order": loop_order, "direct_source_vertex_degrees": source_vertex,
            "full_BV_breaking_degrees": breaking,
            "maximum_positive_epsilon_order_sufficient_for_finite_part": loop_order}


def _evaluate_words(expression, matrices):
    size = next(iter(matrices.values())).rows
    answer = sp.zeros(size)
    for word, coefficient in expression.items():
        term = sp.eye(size)
        for name in word:
            term *= matrices[name]
        answer += sp.Rational(coefficient.numerator, coefficient.denominator) * term
    return answer


def run():
    checks = {}
    through = 9
    triangular = triangular_recovery(through)
    for order in range(through + 1):
        assert triangular[order] == closed_recovery(order)
    checks["ordered_closed_formula_and_independent_recursion_orders"] = through + 1
    # Check the full noncommutative identity at every order, not samples.
    for order in range(through + 1):
        left = {}
        right = triangular[order]
        for j in range(order + 1):
            word = (f"D{j}",) + ((f"R{order-j}",) if order != j else ())
            left = add(left, {word: Fraction(1)})
        for j in range(1, order + 1):
            right = add(right, multiply({(f"R{j}",): Fraction(1)}, triangular[order-j]))
        assert left == right
    checks["complete_noncommuting_Ward_convolution_orders"] = through + 1

    # Concrete exact operators with noncommuting source corrections.
    # The odd differential maps the last two basis vectors to the first two;
    # the even source transformations preserve both two-dimensional blocks.
    size, maximum = 4, 5
    source = {0: sp.eye(size)}
    for j in range(1, maximum + 1):
        source[j] = sp.diag(sp.Matrix([[j, j+1], [2-j, -j]]),
                            sp.Matrix([[1-j, 2*j], [j+2, 1]]))
    differential = {j: sp.zeros(size) for j in range(maximum + 1)}
    differential[0][0, 2] = 1
    differential[0][1, 3] = 1
    differential[1][0, 3] = 1
    differential[1][1, 2] = -2
    differential[2][0, 2] = 3
    recovered = recover_matrices(source, differential, maximum)
    matrices = {f"R{j}": source[j] for j in range(1, maximum + 1)}
    matrices.update({f"D{j}": differential[j] for j in range(maximum + 1)})
    for j in range(maximum + 1):
        assert recovered[j] == _evaluate_words(closed_recovery(j), matrices)
        nilpotency = sp.zeros(size)
        for k in range(j + 1):
            nilpotency += recovered[k] * recovered[j-k]
        assert nilpotency == sp.zeros(size)
    assert source[1] * source[2] != source[2] * source[1]
    assert recovered[2] != differential[2]
    checks["independent_exact_matrix_entries"] = 16 * (maximum + 1)
    checks["recovered_square_zero_convolution_entries"] = 16 * (maximum + 1)
    checks["noncommuting_source_and_naive_Q2_negative_controls"] = True

    for missing in ("ordinary", "effective"):
        s, d = dict(source), dict(differential)
        (s if missing == "ordinary" else d).pop(2)
        try:
            recover_matrices(s, d, maximum)
        except ValueError:
            checks[f"reject_missing_{missing}_second_order"] = True
        else:
            raise AssertionError("Missing amplitude silently treated as zero")
    contaminated = dict(source)
    contaminated[2] = contaminated[2].copy()
    contaminated[2][0, 0] += sp.Float("0.1")
    try:
        recover_matrices(contaminated, differential, maximum)
    except ValueError:
        checks["reject_float_coefficient_input"] = True
    else:
        raise AssertionError("Float input accepted as exact")

    # Independent coefficient extraction of the full quadratic BV breaking.
    # Since action coefficients are even, their odd antibracket is symmetric.
    hbar = sp.Symbol("hbar")
    action = sp.symbols("S0:7")
    formal_square = sp.expand(sum(hbar**j * action[j] for j in range(7))**2 / 2)
    for degree in range(7):
        expected = sum(action[j] * action[degree-j] for j in range(degree+1)) / 2
        assert sp.expand(formal_square.coeff(hbar, degree) - expected) == 0
    checks["full_quadratic_counterterm_breaking_orders"] = 7

    encoded = [{"loop_order": order,
                "ordered_terms": [{"coefficient": str(coefficient), "composition": list(word)}
                                  for word, coefficient in sorted(closed_recovery(order).items())]}
               for order in range(7)]
    result = {
        "scope": "Exact all-order local matching algebra and required input-degree census; no uncomputed SYM graph is assigned a value",
        "notation": {"Rk": "finite local source-matching endomorphism at loop degree k (Z_k in recovery.md)",
                     "Dk": "reference local Ward endomorphism at loop degree k"},
        "checks": checks,
        "source_recovery_coefficients": encoded,
        "counterterm_degree_requirements": [coefficient_requirements(j) for j in range(5)],
        "exact_matrix_control": {str(j): [[str(x) for x in row] for row in recovered[j].tolist()]
                                 for j in range(maximum+1)},
        "boundary": "The physical values of Q_n additionally require the complete original graph inputs and the stated relative-BRST/current identification.",
    }
    output = Path(__file__).with_suffix(".json")
    output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"checks": checks, "output": output.name}, sort_keys=True))
    return result


if __name__ == "__main__":
    run()
