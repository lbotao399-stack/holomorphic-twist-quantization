#!/usr/bin/env python3
"""Independent exchanged-momentum primitive and fermion-exchange review.

The tensor polynomial, momentum balance, Gamma-series division and Ward
exchange are derived here. Scalar boundaries use the independently
written chiral_primitive_review engine, never the primary integral
evaluator. Original Wick enumeration is attributed to its own certificate.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
from math import factorial
from pathlib import Path

import sympy as s

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location(
    "separate_primitive_boundary_review", HERE / "chiral_primitive_review.py")
BOUNDARY = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(BOUNDARY)
epsilon, hat_ratio = BOUNDARY.e, BOUNDARY.h
variables = (BOUNDARY.x, BOUNDARY.y, BOUNDARY.z, BOUNDARY.t, BOUNDARY.w)


def momentum_balance():
    k = s.Matrix([1, 0, 0])
    r = s.Matrix([0, 1, 0])
    p = s.Matrix([0, 0, 1])
    zero = s.zeros(3, 1)
    records = {}
    for exchanged in (False, True):
        chain = (k, r, r + p, r - k) if exchanged else (k, r, r, r - k - p)
        external = (p, zero, -p, zero, zero) if exchanged else (p, zero, zero, zero, -p)
        residuals = (
            chain[0] - (k + p) + external[0],
            -chain[0] + chain[1] + (k - r) + external[1],
            -chain[1] + chain[2] + external[2],
            -chain[2] + chain[3] + (k + p) + external[3],
            -chain[3] - (k - r) + external[4],
        )
        assert all(value == zero for value in residuals)
        records["exchanged" if exchanged else "preceding"] = {
            "chain_in_k_r_p_basis": [list(map(int, value)) for value in chain],
            "outgoing_external_momenta_in_k_r_p_basis":
                [list(map(int, value)) for value in external],
            "all_five_vertex_balances": True,
        }
    return records


def angular_polynomial():
    x, y, z, t, w = variables
    means = [(y-x-1)/2, (t-z-1)/2, (t-z+1)/2, (t-z-y+x)/2]
    dots = {
        (0, 1): (x+z-w)/2,
        (0, 2): (x+z-w)/2 + means[0],
        (0, 3): (z-x-w)/2,
        (1, 2): z + means[1],
        (1, 3): (z-x+w)/2,
        (2, 3): (z-x+w)/2 + means[1] - means[0],
    }
    covariance = {pair: value-means[pair[0]]*means[pair[1]]
                  for pair, value in dots.items()}
    dimension = 3-2*epsilon
    pairings = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
    traces = s.Matrix([covariance[first]*covariance[second]
                       for first, second in pairings])
    trace_matrix = s.Matrix(
        3, 3, lambda row, column: dimension**2 if row == column else dimension)
    fourth_moments = trace_matrix.inv()*traces
    assert s.simplify(trace_matrix*fourth_moments-traces) == s.zeros(3, 1)
    pair_contractions = {pair: -hat_ratio*(1-hat_ratio) for pair in dots}
    pair_contractions[(0, 1)] = hat_ratio*(3+hat_ratio)
    pair_contractions[(2, 3)] = (1-hat_ratio)*(-2*epsilon-hat_ratio)
    result = s.prod(means)*hat_ratio*(1-hat_ratio)
    for pair, coefficient in pair_contractions.items():
        result += coefficient*covariance[pair]/dimension*s.prod(
            means[index] for index in range(4) if index not in pair)
    result += (
        fourth_moments[0]*(3+hat_ratio)*(-2*epsilon-hat_ratio)
        + (fourth_moments[1]+fourth_moments[2])*hat_ratio*(1-hat_ratio))
    return s.Poly(-result, *variables)


def exact_laurent(products):
    """Polynomial division, independent of the primary/reviewer series code."""
    result = {power: s.Integer(0) for power in range(-3, 1)}
    for signature, rational in products.items():
        assert sum(slope*power for slope, power in signature) == 2
        numerator, denominator = s.fraction(s.cancel(epsilon**3*rational))
        numerator, denominator = s.Poly(numerator, epsilon), s.Poly(denominator, epsilon)
        assert denominator.nth(0) != 0
        coefficients = []
        for degree in range(4):
            coefficients.append(s.expand(
                (numerator.nth(degree)-sum(
                    denominator.nth(j)*coefficients[degree-j]
                    for j in range(1, degree+1)))/denominator.nth(0)))
        gamma = [
            s.Integer(1), s.Integer(0),
            s.zeta(2)*sum(power*slope**2 for slope, power in signature)/2,
            -s.zeta(3)*sum(power*slope**3 for slope, power in signature)/3,
        ]
        for degree in range(4):
            result[degree-3] += sum(
                coefficients[degree-j]*gamma[j] for j in range(degree+1))
    return {power: s.factor(value) for power, value in result.items()}


def integration(published):
    polynomial = angular_polynomial()
    assert len(polynomial.terms()) == 60
    target = {tuple(row["indices"]): s.sympify(row["angular_coefficient"])
              for row in published["scalar_integral_ledger"]}
    assert len(target) == 60
    total = {}
    ledger = []
    for powers, coefficient in polynomial.terms():
        indices = tuple(start-power for start, power in zip((1, 1, 1, 1, 2), powers))
        coefficient = s.factor(coefficient)
        assert s.cancel(coefficient-target[indices]) == 0
        if min(indices) > 0:
            assert indices == (1, 1, 1, 1, 1)
            value = BOUNDARY.master()
        else:
            value = BOUNDARY.boundary(indices)
        BOUNDARY.add(total, value, coefficient)
        ledger.append({"indices": indices, "independent_angular_coefficient": str(coefficient)})
    total = {signature: s.factor(s.cancel(rational))
             for signature, rational in total.items()}
    total = {signature: rational for signature, rational in total.items() if rational != 0}
    reference = {
        tuple((s.sympify(c), s.sympify(p)) for c, p in row["Gamma_1_plus_multiple_epsilon_powers"]):
        s.sympify(row["rational_coefficient"])
        for row in published["all_epsilon_scalar"]}
    assert set(total) == set(reference) and len(total) == 2
    for signature, rational in total.items():
        assert s.cancel(rational-reference[signature]) == 0
        assert not rational.atoms(s.Float)
    expanded = exact_laurent(total)
    assert all(expanded[power] == 0 for power in (-3, -2, -1))
    expected = (
        s.Rational(1, 6)+(s.Rational(3, 40)-s.zeta(3)/10)*hat_ratio
        +(s.Rational(47, 120)-3*s.zeta(3)/10)*hat_ratio**2)
    assert s.expand(expanded[0]-expected) == 0
    assert s.expand(expanded[0]-s.sympify(published["finite_full_hat_coefficient"])) == 0
    return {
        "independent_angular_monomials": ledger,
        "all_epsilon_Gamma_products": [
            {"Gamma_1_plus_multiple_epsilon_powers": [[str(c), str(p)] for c, p in signature],
             "rational_coefficient": str(total[signature])}
            for signature in sorted(total)],
        "all_exact_Gamma_quotients_match": True,
        "Laurent_coefficients": {str(power): str(value) for power, value in expanded.items()},
    }


def sign_and_chirality():
    pauli = (
        s.Matrix([[0, 1], [1, 0]]),
        s.Matrix([[0, -s.I], [s.I, 0]]),
        s.diag(1, -1))
    identity, zero = s.eye(2), s.zeros(2)
    gamma4 = [zero.row_join(identity).col_join(identity.row_join(zero))]
    gamma4 += [
        zero.row_join(s.I*value).col_join((-s.I*value).row_join(zero))
        for value in pauli]
    gamma5 = s.diag(1, 1, -1, -1)
    records = []
    for hatted_size in (2, 4):
        if hatted_size == 2:
            hats = pauli
        else:
            hats = (
                s.kronecker_product(pauli[0], identity),
                s.kronecker_product(pauli[1], identity),
                s.kronecker_product(pauli[2], pauli[0]))
        barred = [s.kronecker_product(value, s.eye(hatted_size)) for value in gamma4]
        hatted = [s.kronecker_product(gamma5, value) for value in hats]
        left = s.kronecker_product((s.eye(4)+gamma5)/2, s.eye(hatted_size))
        right = s.eye(4*hatted_size)-left
        k = s.Matrix([1, 2, 3, 4, 2, 3, 4])
        r = s.Matrix([3, 1, -2, 2, 1, 2, 3])
        p = s.Matrix([2, -1, 1, 3, 3, 1, -1])
        full = barred+hatted
        slash = lambda vector, matrices, offset=0: sum(
            (vector[index+offset]*value for index, value in enumerate(matrices)),
            s.zeros(4*hatted_size))
        for state_number in (0, 1):
            state = s.eye(hatted_size)[:, 0] if state_number == 0 else s.Matrix(
                [s.Rational(3, 5), s.Rational(4, 5)]+[0]*(hatted_size-2))
            row = s.kronecker_product(s.eye(4)[0, :], state.T)
            chain = row*slash(k, full)*right*slash(r, full)*left
            chain = chain*slash(r+p, full)*left*slash(r-k, full)*left
            reduced = row*slash(k, barred)*slash(r, barred)
            reduced = reduced*slash(r+p, hatted, 4)*slash(r-k, hatted, 4)
            assert s.expand(chain-reduced) == s.zeros(1, 4*hatted_size)
            records.append({"hatted_size": hatted_size, "state_number": state_number,
                            "open_columns": 4*hatted_size, "all_columns_equal": True})
    count = factorial(3)*2**4
    coefficient = s.Rational(count, factorial(3))*(-s.I)**4*(-1)*s.Rational(1, 2)**4
    assert count == 96 and coefficient == -1
    return {
        "labelled_contractions": count,
        "holomorphic_vertex_permutations": factorial(3),
        "fermion_slot_choices": 2**4,
        "original_expansion": "1/3!",
        "four_fermion_propagators": "(-i)^4",
        "one_antiholomorphic_vertex_sign": "-1",
        "four_original_vertex_halves": "(1/2)^4",
        "canonical_chain_coefficient": str(coefficient),
        "open_chirality_checks": records,
        "independence_limit":
            "Slot interchange signs cancel the antisymmetry of each original Majorana vertex. "
            "The primary source certificate supplies the complete literal 96-graph enumeration; "
            "this review independently checks its canonical-chain normalization and chirality."}


def convergence():
    soft = {
        "k=0": 2-2*epsilon, "r=0": 2-2*epsilon,
        "k=-p": 1-2*epsilon, "r=-p": 2-2*epsilon,
        "k=r": -2*epsilon, "(k,r)=(0,0)": 2-4*epsilon,
        "(k,r)=(-p,-p)": 1-4*epsilon,
        "(k,r)=(0,-p)": 5-4*epsilon,
        "(k,r)=(-p,0)": 4-4*epsilon,
    }
    ultraviolet = {
        "k large, r fixed": -3-2*epsilon,
        "r large, k fixed": -2-2*epsilon,
        "k and r large, difference fixed": -2-2*epsilon,
        "overall": -1-4*epsilon,
    }
    assert all(power.subs(epsilon, 0) > -1 and
               power.subs(epsilon, s.Rational(1, 2)) >= -1 for power in soft.values())
    assert all(power.subs(epsilon, 0) < -1 for name, power in ultraviolet.items()
               if name != "overall")
    return {
        "soft_radial_exponents": {name: str(value) for name, value in soft.items()},
        "ultraviolet_radial_exponents": {name: str(value) for name, value in ultraviolet.items()},
        "original_common_convergence_domain": "0 < Re(epsilon) < 1/2",
        "external_momentum": "p^2>0; all hatted external components retained"}


def fermion_exchange(published):
    first = s.sympify(published["ordinary_primitive_kernels"]["scalar_source"]["finite_full_hat_coefficient"])
    exchanged = s.sympify(published["ordinary_primitive_kernels"]["exchanged_scalar_source"]["finite_full_hat_coefficient"])
    partner = s.sympify(published["actual_classical_partner"]["finite_coefficient"])
    difference = (19-12*s.zeta(3))*hat_ratio*(3-hat_ratio)/120
    assert s.factor(exchanged-first-difference) == 0
    plus = s.Matrix(4, 1, s.symbols("plus0:4"))
    minus = s.Matrix(4, 1, s.symbols("minus0:4"))
    matrix = s.zeros(4)
    entries = s.symbols("charge01 charge02 charge03 charge12 charge13 charge23")
    position = 0
    for row in range(4):
        for column in range(row+1, 4):
            matrix[row, column] = entries[position]
            matrix[column, row] = -entries[position]
            position += 1
    original = exchanged*plus*minus.T-first*minus*plus.T-partner*matrix
    reversed_momenta = first*plus*minus.T-exchanged*minus*plus.T-partner*matrix
    assert s.expand(original+reversed_momenta.T) == s.zeros(4)
    assert s.expand(original+original.T-difference*(plus*minus.T+minus*plus.T)) == s.zeros(4)
    # Direct ordered Grassmann differentiation of the two source monomials
    # and the actual antisymmetric partner density.
    for a in range(4):
        for b in range(4):
            direct = (exchanged*plus[a]*minus[b]-first*minus[a]*plus[b]
                      -partner*(matrix[a, b]-matrix[b, a])/2)
            assert s.expand(original[a, b]-direct) == 0
    return {
        "exchanged_minus_preceding": str(difference),
        "correct_full_vertex":
            "i sqrt(2)/(16 pi^2)^2 sum bar_y^{jab} y_{ell ac} y_{icd} y_{kbd} "
            "{B(h) s_plus^T s_minus - A(h) s_minus^T s_plus "
            "- (1/4-h/2) C_d (1+gamma5)/2}",
        "A(h)": str(first), "B(h)": str(exchanged),
        "h": "hat(p)^2/p^2",
        "joint_momentum_and_output_exchange": "V(0,p)=-V(p,0)^T",
        "fixed_momentum_symmetric_part":
            "(B(h)-A(h)) (s_plus^T s_minus+s_minus^T s_plus)",
        "negative_control": "A common finite coefficient for the two source-row orderings fails.",
        "Majorana_density_factor": "1/2",
        "complete_symbolic_entry_checks": 16,
        "scope":
            "The calculated two-fermion part of (S,R^(2)O)-R^(2)s_0O in this "
            "flavour and momentum channel. No uncalculated Ward term or physical-current match is inferred."}


def certificate():
    published = json.loads((HERE/"chiral_primitive_integrals.json").read_text())
    result = {
        "schema": "stage31-independent-exchanged-chiral-primitive-review-v1",
        "momentum_conservation": momentum_balance(),
        "canonical_source_sign": sign_and_chirality(),
        "independent_integral": integration(
            published["ordinary_primitive_kernels"]["exchanged_scalar_source"]),
        "original_convergence": convergence(),
        "source_partner_exchange": fermion_exchange(published),
        "independence":
            "No primary integral or source-census module is imported. The angular numerator, "
            "momentum balances, Gamma polynomial division, source sign reduction and Ward exchange "
            "are derived here. Scalar boundary integrals reuse the separate independent primitive reviewer.",
        "all_checks_pass": True,
    }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = certificate()
    encoded = json.dumps(result, indent=2, sort_keys=True)+"\n"
    target = Path(__file__).with_suffix(".json")
    if args.check:
        assert target.read_text() == encoded, "Exchanged primitive review changed"
    else:
        target.write_text(encoded)
    print(json.dumps({
        "all_checks_pass": True, "independent_angular_monomials": 60,
        "exact_Gamma_quotients": 2, "open_chirality_checks": 4,
        "all_poles_zero": True,
        "finite_coefficient": result["independent_integral"]["Laurent_coefficients"]["0"],
        "finite_routings_are_distinct": True,
    }), flush=True)


if __name__ == "__main__":
    main()
