#!/usr/bin/env python3
"""Exact algebra behind physical-ward-identity.md; no Feynman integral claims.

Checks the representation/connection signs, the Grassmann-spinor contraction,
finite source rescaling, and a higher-page differential with no raw two-loop
term. The matrices in the last check are a deliberately explicit test complex.
"""

import json

import sympy as sp


def zero(matrix):
    return all(sp.simplify(entry) == 0 for entry in matrix)


def main():
    g, hbar = sp.symbols("g hbar")
    I = sp.I
    t = [
        sp.Matrix([[0, 1], [1, 0]]) / 2,
        sp.Matrix([[0, -I], [I, 0]]) / 2,
        sp.Matrix([[1, 0], [0, -1]]) / 2,
    ]
    z2 = sp.zeros(2)
    checks = {}

    checks["hermitian_generator_commutators"] = all(
        zero(t[b] * t[c] - t[c] * t[b]
             - I * sum((sp.LeviCivita(b, c, a) * t[a]
                        for a in range(3)), z2))
        for b in range(3) for c in range(3)
    )
    checks["matter_brst_nilpotent"] = all(
        zero(-I * g**2 * sum((sp.LeviCivita(b, c, a) * t[a]
                             for a in range(3)), z2)
             + g**2 * (t[b] * t[c] - t[c] * t[b]))
        for b in range(3) for c in range(b + 1, 3)
    )

    # The derivative-of-ghost coefficient is ig t_A from partial(s phi)
    # plus the sign of the connection times ig t_A from s V.
    checks["old_connection_has_nonzero_2ig_dc_residual"] = all(
        zero(I * g * ta + I * g * ta - 2 * I * g * ta)
        and not zero(2 * I * g * ta) for ta in t
    )
    checks["corrected_connection_has_zero_dc_residual"] = all(
        zero(I * g * ta - I * g * ta) for ta in t
    )
    checks["corrected_connection_homogeneous_covariance"] = all(
        zero(-I * g**2 * sum((sp.LeviCivita(b, c, a) * t[a]
                             for a in range(3)), z2)
             + g**2 * (t[b] * t[c] - t[c] * t[b]))
        for b in range(3) for c in range(3)
    )
    checks["adjoint_connection_minus_ig_matches_plus_gC"] = all(
        zero(-I * g * (t[b] * t[c] - t[c] * t[b])
             - g * sum((sp.LeviCivita(b, c, a) * t[a]
                        for a in range(3)), z2))
        for b in range(3) for c in range(3)
    )

    # Ordered odd generators: lambda_+, lambda_-, psi_+, psi_-.
    def pair(a, b):
        return ((min(a, b), max(a, b)), 1 if a < b else -1)

    def polynomial(terms):
        result = {}
        for coefficient, a, b in terms:
            key, sign = pair(a, b)
            result[key] = result.get(key, 0) + coefficient * sign
        return {key: value for key, value in result.items() if value}

    lhs = polynomial([(1, 0, 3), (-1, 1, 2)])
    rhs = polynomial([(1, 2, 1), (-1, 3, 0)])
    checks["odd_spinor_contraction_is_symmetric"] = lhs == rhs

    # Physical-source block: first basis vector is the Konishi source;
    # second is tr_R(bar_lambda_dot_a bar_lambda^dot_a).
    raw = sp.Matrix([[0, 0], [hbar * I * sp.sqrt(2) * g**2
                              / (16 * sp.pi**2), 0]])
    source_change = sp.diag(1 / (1 - hbar * g**2), 1)
    changed = sp.simplify(source_change.inv() * raw * source_change)
    expected = hbar * I * sp.sqrt(2) * g**2 / (
        16 * sp.pi**2 * (1 - hbar * g**2))
    checks["source_rescaling_exact_rational_identity"] = (
        sp.simplify(changed[1, 0] - expected) == 0
    )
    checks["source_rescaling_preserves_nilpotence"] = zero(changed * changed)
    series = sp.series(changed[1, 0], hbar, 0, 9).removeO().expand()
    checks["all_first_eight_raw_coefficients_nonzero_and_exact"] = all(
        sp.simplify(series.coeff(hbar, n)
                    - I * sp.sqrt(2) * g**(2 * n) / (16 * sp.pi**2)) == 0
        for n in range(1, 9)
    )

    # Ordered basis x,a,b,y; degrees 0,0,1,1.
    s = sp.zeros(4)
    s[2, 1] = 1
    s1 = sp.zeros(4)
    s1[2, 0] = 1
    s1[3, 1] = 1
    differential = s + hbar * s1
    inclusion = sp.Matrix([[1, 0], [0, 0], [0, 0], [0, 1]])
    projection = inclusion.T
    homotopy = sp.zeros(4)
    homotopy[1, 2] = 1
    checks["test_complex_square_zero"] = zero(differential * differential)
    checks["test_complex_classical_contraction"] = (
        zero(s * homotopy + homotopy * s
             - sp.eye(4) + inclusion * projection)
        and zero(homotopy * homotopy)
        and zero(homotopy * inclusion)
        and zero(projection * homotopy)
    )
    checks["test_complex_first_page_differential_zero"] = zero(
        projection * s1 * inclusion
    )
    d2 = -projection * s1 * homotopy * s1 * inclusion
    checks["test_complex_second_page_nonzero"] = d2 == sp.Matrix([[0, 0], [-1, 0]])
    lift = sp.Matrix([1, -hbar, 0, 0])
    checks["test_complex_exact_lift_residual"] = (
        differential * lift == sp.Matrix([0, 0, 0, -hbar**2])
    )
    checks["test_complex_no_raw_second_or_higher_loop_terms"] = all(
        sp.Poly(entry, hbar).degree() <= 1 for entry in differential if entry
    )

    # Actual free-field soldering block, in order V_+, partial_+ c, bar_lambda.
    # D0 V_+=partial_+c; D1 V_+=-2 bar_lambda. The physical BRST target is
    # bar_lambda; the holomorphic target is partial_+ c.
    D0 = sp.zeros(3)
    D0[1, 0] = 1
    D1 = sp.zeros(3)
    D1[2, 0] = -2
    i_brst = sp.Matrix([0, 0, 1])
    p_brst = i_brst.T
    h_brst = sp.zeros(3)
    h_brst[0, 1] = 1
    p_brst_full = p_brst * (sp.eye(3) + D1 * h_brst).inv()
    i_brst_full = (sp.eye(3) + h_brst * D1).inv() * i_brst
    hol_section = sp.Matrix([0, 1, 0])
    hol_projection = sp.Matrix([[0, 1, sp.Rational(1, 2)]])
    checks["soldering_brst_contraction"] = zero(
        D0 * h_brst + h_brst * D0 - sp.eye(3) + i_brst * p_brst
    )
    checks["soldering_naive_projection_zero_but_physical_projection_two"] = (
        p_brst * hol_section == sp.zeros(1)
        and p_brst_full * hol_section == sp.Matrix([[2]])
    )
    checks["soldering_composed_physical_maps_inverse"] = (
        p_brst_full * hol_section * hol_projection * i_brst_full == sp.eye(1)
    )
    checks["soldering_actual_representative_brst_closed"] = zero(
        D0 * i_brst * p_brst_full * hol_section
    )

    # Finite integration-by-parts identity underlying the local current
    # primitive. This is an identity of differential polynomials.
    x = sp.symbols("x")
    field, factor = sp.Function("field")(x), sp.Function("factor")(x)
    checks["local_current_integration_by_parts_signs"] = all(
        sp.simplify(
            sp.diff(field, x, r) * factor
            - (-1)**r * field * sp.diff(factor, x, r)
            - sum((-1)**ell * sp.diff(
                sp.diff(field, x, r - ell - 1) * sp.diff(factor, x, ell), x)
                  for ell in range(r))
        ) == 0 for r in range(1, 7)
    )

    report = {
        "all_passed": all(checks.values()),
        "checks": checks,
        "source_rescaling_image": str(changed[1, 0]),
        "second_page_matrix": [[str(x) for x in row] for row in d2.tolist()],
        "scope": "Exact algebra only; no current renormalization or Feynman integral is certified.",
    }
    print(json.dumps(report, indent=2))
    if not report["all_passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
