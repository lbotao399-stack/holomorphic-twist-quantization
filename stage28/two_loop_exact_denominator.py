#!/usr/bin/env python3
"""Exact scalar Taylor denominators for the full two-loop forest driver.

Keys are (denominator_powers3, barred_loop_powers8,
          physical_external_degrees_NE, denominator_hat_powers_2nlines).
Values are Fraction. No tensors, cache state, projections or floats occur.

maximum_order counts powers of the complete denominator shift, not its
degree in the outer loop momentum. The caller must update its inner UV
degree pruning with the returned denominator hatted momentum powers.
"""
from __future__ import annotations

from fractions import Fraction
from numbers import Integral, Rational
from pathlib import Path
import json


def fraction(value):
    if isinstance(value, Fraction):
        return value
    if isinstance(value, Integral):
        return Fraction(int(value))
    if isinstance(value, Rational):
        return Fraction(int(value.numerator), int(value.denominator))
    if getattr(value, "is_Rational", False) is True:
        return Fraction(int(value.p), int(value.q))
    raise TypeError("exact rational input required; floating-point values are rejected")


def add(left, right, multiplier=Fraction(1)):
    multiplier = fraction(multiplier)
    result = dict(left)
    for key, coefficient in right.items():
        value = result.get(key, Fraction(0))+multiplier*coefficient
        if value:
            result[key] = value
        elif key in result:
            del result[key]
    return result


def multiply(left, right, external_degree_limit):
    result = {}
    for (d1, k1, e1, h1), a in left.items():
        for (d2, k2, e2, h2), b in right.items():
            external = tuple(x+y for x, y in zip(e1, e2))
            if sum(external) > external_degree_limit:
                continue
            key = (tuple(x+y for x, y in zip(d1, d2)),
                   tuple(x+y for x, y in zip(k1, k2)), external,
                   tuple(x+y for x, y in zip(h1, h2)))
            coefficient = result.get(key, Fraction(0))+a*b
            if coefficient:
                result[key] = coefficient
            elif key in result:
                del result[key]
    return result


def denominator(base, shift, slot, massive, external_momenta,
                maximum_order=4, external_degree_limit=4,
                line_index=0, number_lines=1):
    """Return the exact requested scalar denominator polynomial.

    base = (c1,c2), shift = (s1,s2,cs):
      base momentum = c1*k+c2*q;
      shift momentum = s1*k+s2*q+sum_j cs[j]*external_momenta[j].
    Every physical external momentum is a complete rational four-vector.

    For an inner CT denominator, base=(+-1,0), shift=(0,s2,cs).
    The complete hatted shift is then
      2*base[0]*s2*(hat k.hat q)+s2**2*hat q**2.
    These powers are stored at positions 2*line_index,2*line_index+1.

    The density key counts the power of the base scalar denominator.
    A massless line is not Taylor-expanded and requires zero shift.
    The exact basis cannot represent hat(k)^2 from a shift. Such a
    routing is rejected instead of returning an incomplete tensor.
    """
    for name, value in (("maximum_order", maximum_order),
                        ("external_degree_limit", external_degree_limit),
                        ("line_index", line_index), ("number_lines", number_lines),
                        ("slot", slot)):
        if not isinstance(value, Integral):
            raise TypeError(name+" must be an integer")
    if maximum_order < 0 or external_degree_limit < 0:
        raise ValueError("orders must be nonnegative")
    if number_lines < 1 or not 0 <= line_index < number_lines:
        raise ValueError("invalid original line index")
    if slot not in (0, 1, 2):
        raise ValueError("denominator slot must be 0, 1 or 2")
    momenta = tuple(tuple(fraction(value) for value in vector) for vector in external_momenta)
    if any(len(vector) != 4 for vector in momenta):
        raise ValueError("every physical external momentum must have four components")
    s1, s2 = fraction(shift[0]), fraction(shift[1])
    cs = tuple(fraction(value) for value in shift[2])
    if len(cs) != len(momenta):
        raise ValueError("external shift length differs from external momentum count")
    external_count = len(momenta)
    zero = ((0, 0, 0), (0,)*8, (0,)*external_count, (0,)*(2*number_lines))
    initial_density = [0, 0, 0]
    initial_density[slot] = 1
    initial = {(tuple(initial_density), zero[1], zero[2], zero[3]): Fraction(1)}
    if not massive:
        if s1 or s2 or any(cs):
            raise ValueError("a massless exact line cannot carry a Taylor shift")
        return initial
    if base is None or len(base) != 2:
        raise ValueError("a massive line needs a two-component base momentum")
    c1, c2 = fraction(base[0]), fraction(base[1])

    def momentum_component(first, second, external_coefficients, mu):
        result = {}
        for offset, coefficient in ((0, first), (4, second)):
            if coefficient:
                powers = [0]*8
                powers[offset+mu] = 1
                result[(zero[0], tuple(powers), zero[2], zero[3])] = coefficient
        for j, coefficient in enumerate(external_coefficients):
            coefficient *= momenta[j][mu]
            if coefficient:
                external = [0]*external_count
                external[j] = 1
                key = (zero[0], zero[1], tuple(external), zero[3])
                result[key] = result.get(key, Fraction(0))+coefficient
        return {key: coefficient for key, coefficient in result.items() if coefficient}

    shift_polynomial = {}
    for mu in range(4):
        base_component = momentum_component(c1, c2, (Fraction(0),)*external_count, mu)
        shift_component = momentum_component(s1, s2, cs, mu)
        shift_polynomial = add(shift_polynomial,
                               multiply(base_component, shift_component, external_degree_limit), 2)
        shift_polynomial = add(shift_polynomial,
                               multiply(shift_component, shift_component, external_degree_limit))
    inner_hat_square = 2*c1*s1+s1*s1
    if inner_hat_square:
        raise ValueError("the requested shift needs a hat(inner)^2 monomial outside this key basis")
    hat_cross = 2*(c1*s2+c2*s1+s1*s2)
    outer_hat_square = 2*c2*s2+s2*s2
    for offset, coefficient in ((0, hat_cross), (1, outer_hat_square)):
        if coefficient:
            powers = [0]*(2*number_lines)
            powers[2*line_index+offset] = 1
            key = (zero[0], zero[1], zero[2], tuple(powers))
            shift_polynomial[key] = shift_polynomial.get(key, Fraction(0))+coefficient

    answer = dict(initial)
    term = initial
    for order in range(1, maximum_order+1):
        product = multiply(term, shift_polynomial, external_degree_limit)
        term = {}
        for (densities, loops, external, hats), coefficient in product.items():
            densities = list(densities)
            densities[slot] += 1
            key = (tuple(densities), loops, external, hats)
            term[key] = -coefficient
        answer = add(answer, term)
    return dict(sorted(answer.items()))


def run():
    import sympy as sp
    import forest_taylor

    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        if not condition:
            raise AssertionError(name)

    simple = denominator((1, 0), (0, 1, ()), 0, True, (),
                         maximum_order=1, external_degree_limit=0,
                         line_index=2, number_lines=5)
    hcross = [0]*10
    hcross[4] = 1
    hsquare = [0]*10
    hsquare[5] = 1
    check("actual_missing_hat_cross_coefficient",
          simple[((2, 0, 0), (0,)*8, (), tuple(hcross))] == -2)
    check("actual_missing_hat_square_coefficient",
          simple[((2, 0, 0), (0,)*8, (), tuple(hsquare))] == -1)
    for mu in range(4):
        cross = [0]*8
        cross[mu] = cross[4+mu] = 1
        square = [0]*8
        square[4+mu] = 2
        check(f"complete_barred_cross_{mu}",
              simple[((2, 0, 0), tuple(cross), (), (0,)*10)] == -2)
        check(f"complete_barred_square_{mu}",
              simple[((2, 0, 0), tuple(square), (), (0,)*10)] == -1)
    check("all_first_binomial_terms_retained", len(simple) == 11)
    check("all_values_exact_Fractions", all(isinstance(value, Fraction) for value in simple.values()))

    # Independent full symbolic comparison with the weighted-degree kernel.
    # This helper retains binomial orders through four, so filter the total
    # outer momentum degree before comparing to forest_taylor's degree four.
    expanded = denominator((1, 0), (0, 1, ()), 0, True, (),
                           maximum_order=4, external_degree_limit=0)
    kk = sp.symbols("k0:4")
    qq = sp.symbols("q0:4")
    scalar_denominator, hc, hs = sp.symbols("denominator hat_cross hat_square")
    actual = 0
    for (density, loops, external, hats), coefficient in expanded.items():
        outer_degree = sum(loops[4:])+hats[0]+2*hats[1]
        if outer_degree > 4:
            continue
        actual += (sp.Rational(coefficient.numerator, coefficient.denominator)
                   *sp.prod(value**power for value, power in zip((*kk, *qq), loops))
                   *hc**hats[0]*hs**hats[1]/scalar_denominator**density[0])
    expected = sum(term.expression(scalar_denominator, sum(k*q for k, q in zip(kk, qq)),
                                   hc, sum(q*q for q in qq), hs)
                   for term in forest_taylor.taylor_denominator(1, 4))
    check("all_unrestricted_symbolic_degree4_coefficients",
          sp.expand(actual-expected) == 0)

    points = ((Fraction(1, 2), Fraction(2, 3), Fraction(-1), Fraction(3, 5)),
              (Fraction(2), Fraction(-1, 4), Fraction(5, 7), Fraction(-1, 3)))
    physical = denominator((0, -1), (0, 0, (Fraction(2, 3), Fraction(-3, 2))),
                           2, True, points, maximum_order=4, external_degree_limit=4,
                           line_index=4, number_lines=5)
    z0, z1 = sp.symbols("external0 external1")
    physical_expression = 0
    for (density, loops, degrees, hats), coefficient in physical.items():
        physical_expression += (
            sp.Rational(coefficient.numerator, coefficient.denominator)
            *sp.prod(value**power for value, power in zip((*kk, *qq), loops))
            *z0**degrees[0]*z1**degrees[1]/scalar_denominator**density[2])
    check("physical_shift_has_no_hat_terms", all(not any(key[3]) for key in physical))
    shift_vector = [sp.Rational(2, 3)*sp.Rational(points[0][mu])*z0
                    -sp.Rational(3, 2)*sp.Rational(points[1][mu])*z1 for mu in range(4)]
    full_shift = sum(-2*qq[mu]*shift_vector[mu]+shift_vector[mu]**2 for mu in range(4))
    residual = sp.Poly(sp.expand((scalar_denominator+full_shift)*physical_expression-1), z0, z1)
    for powers, coefficient in residual.terms():
        if sum(powers) <= 4:
            check("physical_inverse_identity_"+str(powers), sp.expand(coefficient) == 0)
    check("physical_polynomial_has_all_original_four_coordinates",
          all(any(loops[4+mu] for density, loops, degrees, hats in physical) for mu in range(4)))
    check("physical_degree_pruning", all(sum(key[2]) <= 4 for key in physical))

    massless = denominator(None, (0, 0, (0, 0)), 1, False, points,
                           line_index=0, number_lines=5)
    check("massless_line_exact", massless == {((0, 1, 0), (0,)*8, (0, 0), (0,)*10): Fraction(1)})
    bad_calls = [
        lambda: denominator((1., 0), (0, 1, ()), 0, True, ()),
        lambda: denominator((1, 0), (0, 1., ()), 0, True, ()),
        lambda: denominator((1, 0), (0, 0, (1,)), 0, True, ((1., 0, 0, 0),)),
        lambda: denominator((1, 0), (1, 0, ()), 0, True, ()),
        lambda: denominator((1, -1), (0, 1, ()), 1, False, ()),
    ]
    for j, bad in enumerate(bad_calls):
        try:
            bad()
            rejected = False
        except (TypeError, ValueError):
            rejected = True
        check("incomplete_or_inexact_input_rejected_"+str(j), rejected)

    output = {
        "scope": "Exact scalar Taylor denominator helper for the complete full-tensor two-loop driver; no graph sum is asserted",
        "key_contract": ["denominator_powers3", "barred_loop_powers8",
                         "physical_external_degrees_NE", "denominator_hat_powers_2nlines"],
        "coefficient_ring": "fractions.Fraction, no floating input or arithmetic",
        "hat_positions": "2*line_index counts hat(inner).hat(outer), 2*line_index+1 counts hat(outer)^2",
        "maximum_order": "binomial order in 2 base.shift+shift^2; the outer-loop degree is not truncated by the physical-external-degree limit",
        "inner_UV_requirement": "Include h[2*line_index] in the inner numerator degree before pruning; attach all denominator hat nodes before Gaussian/Clifford sewing",
        "first_binomial_example": [
            {"key": [list(part) for part in key], "coefficient": str(value)}
            for key, value in simple.items()],
        "complete_binomial_order4_term_count": len(expanded),
        "unrestricted_physical_shift_term_count": len(physical),
        "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks,
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(output, indent=2)+"\n")
    print(json.dumps({"check_count": len(checks), "all_checks_pass": all(checks.values()),
                      "complete_binomial_order4_term_count": len(expanded),
                      "unrestricted_physical_shift_term_count": len(physical)}, indent=2))


if __name__ == "__main__":
    run()
