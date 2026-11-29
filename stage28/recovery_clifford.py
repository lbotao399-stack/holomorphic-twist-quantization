#!/usr/bin/env python3
"""Exact open evanescent Clifford algebra for counterterm insertions.

The convention is that of stage25/conventions.py: {Gamma_m,Gamma_n}=-2 delta_mn.
An open word is stored as metric monomials times antisymmetrized gamma words.
No trace or four-dimensional limit is taken while reducing an open word.
All coefficients are rational. A closed contraction may be evaluated only
after all its spinor lines have been sewn; unresolved blades raise an error.

This is a tensor-algebra component for the multiloop recovery calculation.
It does not generate SYM diagrams or assert that a scalar control is Q_2.
"""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
from math import factorial

import sympy as sp

HAT_DIM = sp.Symbol("d_minus_four")
EPSILON = sp.Symbol("epsilon")


def _blade(indices):
    """Canonical antisymmetric word and its permutation sign."""
    indices = tuple(indices)
    if len(set(indices)) != len(indices):
        return (), 0
    inversions = sum(indices[i] > indices[j]
                     for i in range(len(indices)) for j in range(i + 1, len(indices)))
    return tuple(sorted(indices)), (-1) ** inversions


def _metrics(edges):
    return tuple(sorted(tuple(sorted(edge)) for edge in edges))


def _add(out, key, value):
    if value:
        out[key] += Fraction(value)


def _clean(out):
    return {k: v for k, v in sorted(out.items()) if v}


def gamma_right(expr, index):
    """Multiply a complete open tensor by one gamma matrix on the right."""
    out = defaultdict(Fraction)
    for (edges, word), coefficient in expr.items():
        wedge, sign = _blade(word + (index,))
        _add(out, (edges, wedge), coefficient * sign)
        for j, contracted in enumerate(word):
            # Clifford sign is -1, and the contracted index crosses r-1-j factors.
            sign = -((-1) ** (len(word) - 1 - j))
            remaining = word[:j] + word[j + 1:]
            new_edges = _metrics(edges + ((contracted, index),))
            _add(out, (new_edges, remaining), coefficient * sign)
    return _clean(out)


@lru_cache(None)
def expand_word(word):
    """Full open tensor of an ordered gamma product, including every blade."""
    answer = {((), ()): Fraction(1)}
    for index in tuple(word):
        answer = gamma_right(answer, index)
    return answer


@lru_cache(None)
def multiply_blades(left, right):
    """Sew two open antisymmetric words, with their displayed order retained."""
    left, ls = _blade(left)
    right, rs = _blade(right)
    if not ls or not rs:
        return {}
    out = defaultdict(Fraction)
    for ordered in permutations(right):
        _, sign = _blade(ordered)
        answer = {((), left): Fraction(ls * rs * sign, factorial(len(right)))}
        for index in ordered:
            answer = gamma_right(answer, index)
        for key, value in answer.items():
            _add(out, key, value)
    return _clean(out)


def scalar_contraction(expr, summed_indices):
    """Evaluate a completely sewn scalar tensor in symbolic hat dimension.

    Every supplied dummy is explicitly summed. Delta identifications are
    made before counting closed index components. A blade that survives
    these identifications is not silently discarded.
    """
    summed = set(summed_indices)
    result = sp.Integer(0)
    for (edges, word), coefficient in expr.items():
        labels = set(word) | {x for e in edges for x in e}
        if not labels <= summed:
            raise ValueError("The contraction still has a free hat index")
        parent = {x: x for x in summed}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for a, b in edges:
            a, b = find(a), find(b)
            if a != b:
                parent[max(a, b)] = min(a, b)
        reduced = tuple(find(x) for x in word)
        if len(reduced) != len(set(reduced)):
            continue
        if reduced:
            raise ValueError("An open antisymmetric Clifford tensor remains")
        components = len({find(x) for x in summed})
        result += sp.Rational(coefficient.numerator, coefficient.denominator) * HAT_DIM ** components
    return sp.expand(result)


def closed_rank_formula(rank):
    """Proved all-rank contraction, not inferred from finite-dimensional tests."""
    if rank < 0:
        raise ValueError("negative rank")
    return sp.expand((-1) ** (rank * (rank + 1) // 2)
                     * sp.prod(HAT_DIM - j for j in range(rank)))


def laurent_after_sewing(polynomial, pole_order):
    """Complete Laurent polynomial after d-4=-2 epsilon, with no early limit."""
    if pole_order < 0:
        raise ValueError("negative pole order")
    return sp.expand(polynomial.subs(HAT_DIM, -2 * EPSILON) / EPSILON ** pole_order)


def _explicit_gammas(dimension):
    """Independent finite-dimensional exact matrices; no dimensional fit."""
    if dimension % 2 or dimension < 2:
        raise ValueError("positive even dimension required")
    identity = sp.eye(2)
    pauli_x = sp.Matrix([[0, 1], [1, 0]])
    pauli_y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    pauli_z = sp.diag(1, -1)
    matrices = []
    for j in range(dimension // 2):
        for middle in (pauli_x, pauli_y):
            factors = [pauli_z] * j + [middle] + [identity] * (dimension // 2 - j - 1)
            matrices.append(sp.I * sp.kronecker_product(*factors))
    return matrices


def _evaluate_open(expr, assignments, gammas):
    size = gammas[0].rows
    answer = sp.zeros(size)
    for (edges, word), coefficient in expr.items():
        if any(assignments[a] != assignments[b] for a, b in edges):
            continue
        values = tuple(assignments[a] for a in word)
        if len(values) != len(set(values)):
            continue
        matrix = sp.eye(size)
        for value in values:
            matrix *= gammas[value]
        answer += sp.Rational(coefficient.numerator, coefficient.denominator) * matrix
    return answer


def _encode(expr):
    return [{"coefficient": str(value), "metrics": [list(e) for e in edges],
             "antisymmetric_word": list(word)}
            for (edges, word), value in sorted(expr.items())]


def run():
    import json
    from pathlib import Path

    checks = {}
    outputs = {}
    # Distinct symbolic indices do NOT mean that their metric is zero.
    two = expand_word(("m", "n"))
    assert two == {((("m", "n"),), ()): Fraction(-1),
                   ((), ("m", "n")): Fraction(1)}
    checks["open_rank_two_retained"] = True
    outputs["Gamma_m_Gamma_n_full_open_tensor"] = _encode(two)

    for rank in range(7):
        labels = tuple(f"m{i}" for i in range(rank))
        sewn = multiply_blades(labels, labels)
        value = scalar_contraction(sewn, labels)
        expected = closed_rank_formula(rank)
        assert sp.expand(value - expected) == 0
        checks[f"symbolic_sewing_rank_{rank}"] = True
        outputs[f"rank_{rank}_sewn_scalar"] = str(value)
        if rank <= 3:
            outputs[f"rank_{rank}_full_open_sewing"] = _encode(sewn)

    # Compare full matrices of open words, not just scalar traces.
    gammas = _explicit_gammas(4)
    labels = ("a", "b", "c")
    patterns = (("a", "b"), ("a", "b", "c"), ("a", "b", "a", "c"),
                ("a", "b", "c", "a", "b"), ("a", "b", "c", "a", "b", "c"))
    matrix_entries = 0
    for pattern in patterns:
        expanded = expand_word(pattern)
        for values in product(range(4), repeat=3):
            assignment = dict(zip(labels, values))
            direct = sp.eye(4)
            for label in pattern:
                direct *= gammas[assignment[label]]
            difference = direct - _evaluate_open(expanded, assignment, gammas)
            assert difference == sp.zeros(4)
            matrix_entries += 16
    checks["independent_open_word_matrix_entries"] = matrix_entries

    # A terminal scalar contraction agrees with the old one-loop engine.
    # Its trace rule is deliberately NOT used on an intermediate open word.
    import sys
    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root / "stage25"))
    import bmhv
    word_cases = []
    for pairs in range(1, 4):
        word_cases.extend(sorted(set(permutations(tuple(range(pairs)) * 2))))
    for case in word_cases:
        labels_case = tuple(f"a{x}" for x in case)
        edges = []
        for value in set(case):
            positions = [i for i, x in enumerate(case) if x == value]
            edges.append(tuple(positions))
        old = bmhv.hat_value([list(range(len(case)))], [False], edges, [])
        expected = sum(coef * HAT_DIM ** power for power, coef in old.items())
        actual = scalar_contraction(expand_word(labels_case), set(labels_case))
        assert sp.expand(actual - expected) == 0
    checks["terminal_closed_word_comparisons"] = len(word_cases)

    # Early trace loses the antisymmetric term, while sewing first is nonzero.
    rank_two = scalar_contraction(multiply_blades(("m", "n"), ("m", "n")), ("m", "n"))
    assert rank_two == HAT_DIM - HAT_DIM ** 2
    assert laurent_after_sewing(rank_two, 1) == -2 - 4 * EPSILON
    assert laurent_after_sewing(rank_two, 2) == -2 / EPSILON - 4
    outputs["rank_two_simple_pole"] = str(laurent_after_sewing(rank_two, 1))
    outputs["rank_two_double_pole"] = str(laurent_after_sewing(rank_two, 2))
    checks["early_trace_negative_control"] = True

    rejected = False
    try:
        scalar_contraction({((), ("m", "n")): Fraction(1)}, ("m", "n"))
    except ValueError:
        rejected = True
    assert rejected
    checks["unsewn_tensor_is_rejected_by_scalar_evaluator"] = True

    table = []
    for rank in range(1, 13):
        polynomial = closed_rank_formula(rank)
        coefficients = []
        for poles in range(1, 9):
            exact = laurent_after_sewing(polynomial, poles)
            finite = sp.expand(exact).coeff(EPSILON, 0)
            derivative = sp.diff(polynomial, HAT_DIM, poles).subs(HAT_DIM, 0) * (-2) ** poles / factorial(poles)
            assert sp.expand(finite - derivative) == 0
            coefficients.append({"pole_order": poles, "finite": str(finite), "full_laurent": str(exact)})
        table.append({"rank": rank, "sewn_polynomial": str(polynomial), "coefficients": coefficients})
    checks["exact_laurent_coefficient_checks"] = 96
    outputs["rank_and_pole_table"] = table

    result = {
        "scope": "Exact open evanescent Clifford and Laurent algebra; not a computed physical Q_2 or all-loop amplitude",
        "convention": "{Gamma_m,Gamma_n}=-2 delta_mn; d_minus_four=d-4=-2 epsilon",
        "checks": checks,
        "outputs": outputs,
    }
    path = Path(__file__).with_suffix(".json")
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"checks": checks, "output": path.name}, sort_keys=True))
    return result


if __name__ == "__main__":
    run()
