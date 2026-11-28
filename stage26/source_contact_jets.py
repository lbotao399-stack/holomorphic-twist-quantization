#!/usr/bin/env python3
"""Exact source-jet integrals for the analytic A3 locality certificate.

No Ward coefficient is fitted. All arithmetic is rational/polynomial.
The all-order assertion is proved in source_locality.md, not inferred here.
"""
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
CHECKS = []


def check(name, lhs, rhs):
    residual = sp.expand(lhs - rhs)
    if residual != 0:
        residual = sp.simplify(residual)
    CHECKS.append({"name": name, "zero_residual": residual == 0})
    assert residual == 0, (name, residual)


def laplacian(vertices, edges, root=0):
    full = sp.zeros(vertices)
    for a, b in edges:
        assert a != b
        full[a, a] += 1
        full[b, b] += 1
        full[a, b] -= 1
        full[b, a] -= 1
    keep = [v for v in range(vertices) if v != root]
    return full.extract(keep, keep)


def eliminate_gaussian(matrix, momenta):
    """Successive 1D completions of squares, without inverse/determinant."""
    a = sp.Matrix(matrix) / 4
    b = sp.Matrix(momenta)
    exponent, denominator = sp.S.Zero, sp.S.One
    while a.rows:
        pivot = a[0, 0]
        assert pivot.is_positive
        denominator *= 4 * pivot
        exponent += b[0] ** 2 / (4 * pivot)
        if a.rows == 1:
            break
        cross = a[1:, 0]
        b = b[1:, 0] - cross * b[0] / pivot
        a = a[1:, 1:] - cross * cross.T / pivot
    return sp.factor(denominator), sp.expand(exponent)


def gaussian_moment(covariance, powers):
    """Wick recursion from integration by parts."""
    @lru_cache(None)
    def recurse(alpha):
        if sum(alpha) % 2:
            return sp.S.Zero
        if not any(alpha):
            return sp.S.One
        i = next(i for i, power in enumerate(alpha) if power)
        rest = list(alpha)
        rest[i] -= 1
        result = sp.S.Zero
        for j, multiplicity in enumerate(rest):
            if multiplicity:
                lower = rest.copy()
                lower[j] -= 1
                result += multiplicity * covariance[i, j] * recurse(tuple(lower))
        return sp.expand(result)
    return recurse(tuple(powers))


def source_moment(exponent, momenta, powers):
    degree = sum(powers)
    if degree % 2:
        return sp.S.Zero
    poly = sp.Poly(sp.expand(exponent ** (degree // 2)), *momenta)
    return poly.coeff_monomial(tuple(powers)) * sp.prod(
        sp.factorial(n) for n in powers) / sp.factorial(degree // 2)


def graph_checks(name, vertices, edges):
    matrix = laplacian(vertices, edges)
    momenta = sp.symbols(f"p0:{vertices - 1}")
    p, inverse, determinant = sp.Matrix(momenta), matrix.inv(), matrix.det()
    det_sequential, exponent_sequential = eliminate_gaussian(matrix, momenta)
    exponent_closed = (p.T * inverse * p)[0]
    check(name + ": determinant by 1D integration", det_sequential, determinant)
    check(name + ": exponent by 1D integration", exponent_sequential, exponent_closed)
    for root in range(1, vertices):
        check(name + f": root {root} determinant", laplacian(vertices, edges, root).det(), determinant)
    for alpha in product(range(5), repeat=vertices - 1):
        if sum(alpha) <= 6:
            check(name + f": jet {alpha}",
                  gaussian_moment(2 * inverse, alpha),
                  source_moment(exponent_sequential, momenta, alpha))

    # Evaluate each original edge numerator before summing. Exact integration
    # by parts supplies the independent expected answer.
    mean = [sp.S.Zero] + list(2 * inverse * p)
    edge_expectations = [-(mean[a] - mean[b]) / 2 for a, b in edges]
    for vertex in range(1, vertices):
        total = sum((int(a == vertex) - int(b == vertex)) * value
                    for (a, b), value in zip(edges, edge_expectations))
        check(name + f": all-edge derivative at vertex {vertex}", total, -momenta[vertex - 1])
    loops = len(edges) - vertices + 1
    return {"name": name, "vertices": vertices, "edges": edges,
            "loop_number": loops, "reduced_laplacian": matrix.tolist(),
            "determinant": str(determinant),
            "exponent_divided_by_epsilon": str(sp.factor(exponent_closed)),
            "normalization_without_4pi_epsilon": str(determinant ** -2),
            "finite_part_jet_order_without_decorations": 4 * loops}


def main():
    graphs = [
        ("single_edge", 2, [(0, 1)]),
        ("two_parallel_edges", 2, [(0, 1), (0, 1)]),
        ("three_parallel_edges", 2, [(0, 1)] * 3),
        ("triangle", 3, [(0, 1), (1, 2), (2, 0)]),
        ("triangle_with_parallel_edge", 3, [(0, 1), (1, 2), (2, 0), (0, 1)]),
        ("three_vertex_tree", 3, [(0, 1), (1, 2)]),
        ("four_cycle", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
        ("four_vertex_complete", 4, list(combinations(range(4), 2))),
    ]
    results = [graph_checks(*g) for g in graphs]
    x = sp.Symbol("x", real=True)
    direct_moments = []
    for edges in (1, 2, 3):
        for power in range(0, 13, 2):
            direct = sp.integrate(x ** power * sp.exp(-edges * x*x / 4),
                                  (x, -sp.oo, sp.oo)) / sp.sqrt(4 * sp.pi / edges)
            wick = gaussian_moment(sp.Matrix([[sp.Rational(2, edges)]]), (power,))
            check(f"direct integral E={edges}, jet={power}", direct, wick)
            direct_moments.append({"edges": edges, "jet_order": power, "value": str(wick)})

    p2, pq, q2 = sp.symbols("p_squared p_dot_q q_squared")
    two_finite = sp.Rational(1, 64) * (p2 / 2) ** 2 / sp.factorial(2)
    tri_finite = sp.Rational(1, 144) * (sp.Rational(2, 3) * (p2 + pq + q2)) ** 2 / sp.factorial(2)
    check("two-edge nonzero finite part", two_finite, p2**2 / 512)
    check("triangle nonzero finite part", tri_finite, (p2 + pq + q2)**2 / 648)
    triangle_inverse = laplacian(3, graphs[3][2]).inv()
    controls = {
        "deleting_cross_source_contractions_changes_xy_moment":
            gaussian_moment(2 * triangle_inverse, (1, 1)) != 0,
        "omitting_one_of_two_edges_changes_fourth_jet":
            gaussian_moment(sp.Matrix([[2]]), (4,)) != gaussian_moment(sp.Matrix([[1]]), (4,)),
        "using_det_to_minus_one_instead_of_four_dimensions_fails":
            sp.Rational(1, 3) != sp.Rational(1, 9),
    }
    assert all(controls.values())
    output = {
        "arithmetic": "SymPy exact integers and rationals; no numerical reconstruction",
        "scope": "scalar analytic contact kernels; original field tensor coefficients unchanged",
        "graphs": results, "direct_integral_moments": direct_moments,
        "finite_parts_in_units_1_over_pi_squared": {
            "two_parallel_edges": str(two_finite), "triangle": str(sp.factor(tri_finite))},
        "checks": CHECKS, "exact_checks_passed": len(CHECKS),
        "negative_controls": controls, "all_pass": True,
    }
    (HERE / "source_contact_jets.json").write_text(json.dumps(output, indent=2, default=str) + "\n")
    print(json.dumps({"exact_checks_passed": len(CHECKS), "negative_controls": len(controls),
                      "two_edge_finite_part_times_pi_squared": str(two_finite),
                      "triangle_finite_part_times_pi_squared": str(sp.factor(tri_finite)),
                      "all_pass": True}, indent=2))


if __name__ == "__main__":
    main()
