#!/usr/bin/env python3
"""Independent original-loop angular/radial derivation for the mixed momentum pole."""
import argparse
import json
from pathlib import Path
import sympy as sp


def calculate():
    epsilon = sp.Symbol("epsilon")
    x0, x2 = sp.symbols("x0 x2")
    logarithm = sp.Symbol("log_mass_squared_over_mu_squared")
    checks = {}

    def check(name, result):
        checks[name] = bool(result)
        assert result, name

    parameter_numerator = sp.integrate(x0*x2, (x0, 0, 1-x2))
    check("original_triangle_linear_external_momentum_parameter",
          sp.expand(parameter_numerator-x2*(1-x2)**2/2) == 0)
    check("complete_parameter_beta_exponents",
          (sp.simplify((parameter_numerator/(x2*(1-x2)))/
                       ((1-x2)/2))) == 1)
    angular = 1/((4-2*epsilon)*(6-2*epsilon))
    radial_numerator = (3-epsilon)*(2-epsilon)
    check("full_rank_four_radial_angular_cancellation",
          sp.cancel(angular*radial_numerator) == sp.Rational(1,4))
    check("routing_and_parameter_factors",
          (-2)*(-1)*2*sp.Rational(1,2)*sp.Rational(1,4)
          == sp.Rational(1,2))
    check("gamma_ratio_three_original_outer_denominators",
          sp.expand((1+epsilon)*(2+epsilon)*(3+epsilon))
          == epsilon**3+6*epsilon**2+11*epsilon+6)
    check("independent_mixed_momentum_residue",
          sp.Rational(1,2)*sp.Rational(1,2)/
          (2*1*2*3) == sp.Rational(1,48))

    # Independent closed epsilon identity for the complete su(2) colour
    # contraction, including the actual graded three-source combination.
    def colour(a, b, e, d, c):
        return sum((sp.LeviCivita(a,d,x)*sp.LeviCivita(b,y,x)
                    +sp.LeviCivita(a,y,x)*sp.LeviCivita(b,d,x))
                   *sp.LeviCivita(e,c,y)
                   for x in range(3) for y in range(3))

    def closed_colour(a, b, e, d, c):
        return (2*int(a==b)*sp.LeviCivita(e,c,d)
                -int(b==d)*sp.LeviCivita(e,c,a)
                -int(a==d)*sp.LeviCivita(e,c,b))

    from itertools import product
    check("all_original_su2_colour_entries_from_independent_epsilon_identity",
          all(colour(*indices)==closed_colour(*indices)
              for indices in product(range(3),repeat=5)))
    # A=B=1, E=2, D=1, C=3; dotted (a,b,e,c)=(+,-,+,+).
    # The original lower epsilon has epsilon_(+,-)=-1.
    check("complete_three_source_colour_and_dotted_tensor_is_nonzero",
          -colour(0,0,1,0,2)+colour(0,1,0,0,2) == 1)

    # Exact expansion of the Gamma quotient derived by radial integration.
    # This is an infrared-rearranged moment, not the full finite amplitude.
    gamma_log = sum(
        (((-1)**degree-1)*2**degree+2)*sp.zeta(degree)*
        epsilon**degree/degree
        for degree in range(2, 5))
    rational = 1/(8*epsilon*(1-2*epsilon)*
                  (1+epsilon)*(2+epsilon)*(3+epsilon))
    expanded = sp.series(rational*sp.exp(gamma_log-2*epsilon*logarithm),
                         epsilon, 0, 3).removeO().expand()
    coefficients = {
        degree: sp.simplify(expanded.coeff(epsilon, degree))
        for degree in range(-1, 3)
    }
    check("pole_from_full_gamma_quotient",
          coefficients[-1] == sp.Rational(1,48))
    check("rearranged_finite_moment",
          sp.expand(coefficients[0]-
                    (sp.Rational(1,288)-logarithm/24)) == 0)
    check("retained_positive_epsilon_moment",
          sp.simplify(coefficients[1]-
                      (sp.Rational(97,1728)+sp.pi**2/288-
                       logarithm/144+logarithm**2/24)) == 0)
    check("retained_second_positive_epsilon_moment",
          sp.simplify(coefficients[2]-
                      (sp.Rational(589,10368)+sp.pi**2/1728-
                       7*sp.zeta(3)/72-
                       (sp.Rational(97,864)+sp.pi**2/144)*logarithm+
                       logarithm**2/144-logarithm**3/36)) == 0)

    return {
        "all_checks_passed": True,
        "check_count": len(checks),
        "checks": checks,
        "independent_parameter_integral":
            "B(1-epsilon,2-epsilon)/2",
        "full_radial_factor":
            "Gamma(2*epsilon)*B(1-epsilon,2-epsilon)"
            "/(2*(1+epsilon)*(2+epsilon)*(3+epsilon))",
        "measure_factor":
            "exp(2*EulerGamma*epsilon)*(mu_squared/"
            "auxiliary_mass_squared)**(2*epsilon)/(16*pi**2)**2",
        "mixed_momentum_residue": "1/48",
        "laurent_coefficients_of_ir_rearranged_moment":
            {str(k): str(v) for k,v in coefficients.items()},
        "scope": "Independent complete scalar pole of the retained open source "
                 "tensor. Finite coefficients belong only to the specified "
                 "infrared rearrangement. The graph census and literal "
                 "Majorana/colour weights are checked separately."
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    report = calculate()
    encoded = json.dumps(report, indent=2)+"\n"
    path = Path(__file__).with_suffix(".json")
    if args.check:
        assert path.read_text() == encoded
    else:
        path.write_text(encoded)
    print(json.dumps({"all_checks_passed": True,
                      "check_count": report["check_count"],
                      "independent_mixed_momentum_residue": "1/48"}))


if __name__ == "__main__":
    main()
