#!/usr/bin/env python3
"""Independent exact review of the ordinary two-hatted-vector triangle.

The ordered open source kernel is nonzero despite its vanishing pole.
The q=-p specialization is evaluated meromorphically, not merely at
epsilon degree zero.  Majorana and colour weights are separate inputs.
"""
from __future__ import annotations

import argparse
from itertools import product
import json
from pathlib import Path
import sys

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"stage25"))
import conventions as CV


def run():
    checks = {}
    def equal(name, actual, expected=0):
        difference = actual-expected
        ok = difference.applyfunc(sp.simplify) == sp.zeros(*difference.shape) if isinstance(difference, sp.MatrixBase) else sp.simplify(difference) == 0
        checks[name] = bool(ok)
        assert ok, (name, actual, expected)

    gamma1 = sp.Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]])
    gamma2 = sp.Matrix([[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]])
    hats = (gamma1, gamma2, gamma1*gamma2)
    state = sp.eye(4)[:, 0]
    gammas = [sp.kronecker_product(g, sp.eye(4)) for g in CV.GAMMA]
    gammas += [sp.kronecker_product(CV.G5, g) for g in hats]
    charge_inverse = sp.kronecker_product(CV.C4.inv(), sp.eye(4))
    momentum = (1, 2, -1, 3, 2, -2, 1)
    slash = sum((p*g for p, g in zip(momentum, gammas)), sp.zeros(16))
    norm = sum(p*p for p in momentum)

    # Independent full-matrix replay of the formal d-dimensional
    # three-gamma sandwich.  The symbolic proof is just the Clifford
    # anticommutator; these checks retain every original matrix entry.
    for m, n in product(range(4, 7), repeat=2):
        lhs = sum((g*gammas[m]*slash*gammas[n]*g for g in gammas), sp.zeros(16))
        rhs = ((len(gammas)-6)*gammas[m]*slash*gammas[n]
               +4*(-momentum[m]*gammas[n]+int(m == n)*slash-momentum[n]*gammas[m]))
        equal(f"full_open_three_gamma_sandwich_{m}_{n}", lhs, rhs)
        word = slash*gammas[m]*slash*gammas[n]*slash
        reduced = norm*gammas[m]*gammas[n]*slash-2*momentum[m]*norm*gammas[n]+4*momentum[m]*momentum[n]*slash
        equal(f"zero_source_momentum_cubic_word_{m}_{n}", word, reduced)
        for a, b in product((2, 3), repeat=2):
            row = sp.kronecker_product(sp.eye(4)[a, :], state.T)
            col = sp.kronecker_product(sp.eye(4)[:, b], state)
            hat_slash = sum((momentum[4+j]*hats[j] for j in range(3)), sp.zeros(4))
            expected = -norm*CV.C4.inv()[a, b]*(state.T*hats[m-4]*hats[n-4]*hat_slash*state)[0]
            equal(f"original_dotted_source_rank3_{m}_{n}_{a}_{b}",
                  (row*word*charge_inverse*col)[0], expected)

    epsilon, x, logp = sp.symbols("epsilon x log_p2_over_mu2")
    dimension = 4-2*epsilon
    equal("ordered_metric_zero_pole_at_q_minus_p",
          sp.integrate((1-x)*(-2+6*x), (x, 0, 1)))
    explicit_epsilon = sp.integrate((1-x)*(-2-2*x)/2, (x, 0, 1))
    logarithmic = -sp.integrate((1-x)*(-2+6*x)*(sp.log(x)+sp.log(1-x))/2, (x, 0, 1))
    cubic = -sp.integrate(x*(1-x), (x, 0, 1))
    equal("finite_explicit_dimension_tail", explicit_epsilon, -sp.Rational(2, 3))
    equal("finite_parameter_logarithm", logarithmic, -sp.Rational(1, 6))
    equal("finite_cubic_numerator", cubic, -sp.Rational(1, 6))
    equal("complete_nonzero_finite_ordered_kernel", explicit_epsilon+logarithmic+cubic, -1)

    # Divide by Gamma(epsilon)*B(1-epsilon,2-epsilon); the ratio of
    # the second beta integral is exactly (1-epsilon)/(3-2epsilon).
    metric_and_cubic = ((dimension-6)/2
                        +((dimension+2)/2-epsilon)*(1-epsilon)/(3-2*epsilon))
    equal("exact_meromorphic_beta_cancellation", metric_and_cubic, -2*epsilon)
    equal("beta_factor_reduction",
          (1-epsilon)/(2-2*epsilon), sp.Rational(1, 2))

    log_series = ((2-logp)*epsilon
                  +(2-sp.zeta(2)/2)*epsilon**2
                  +(sp.Rational(8, 3)-7*sp.zeta(3)/3)*epsilon**3)
    regular = sp.series(sp.exp(log_series), epsilon, 0, 4).removeO().expand()
    expected = {
        0: 1,
        1: 2-logp,
        2: 4-2*logp+logp**2/2-sp.pi**2/12,
        3: 8-4*logp+logp**2-logp**3/6-sp.pi**2/6+sp.pi**2*logp/12-7*sp.zeta(3)/3,
    }
    for power, value in expected.items():
        equal(f"retained_positive_epsilon_coefficient_{power}", regular.coeff(epsilon, power), value)
    return {
        "schema": "stage30-independent-finite-ordered-triangle-v1",
        "route": "fermions k,k+p,k+p+q; vectors M(p),N(q)",
        "original_full_ordered_numerator": "slash(k) gamma_M slash(k+p) gamma_N slash(k+p+q) C_d^{-1}",
        "formal_full_gaussian_word": "(d-2)[gamma_M gamma_N slash(C)+slash(A) gamma_M gamma_N]+(d-6)gamma_M slash(B) gamma_N+4[-B_M gamma_N+g_MN slash(B)-B_N gamma_M], A=-(1-x0)p-x2q, B=x0p-x2q, C=x0p+(1-x2)q",
        "exact_q_minus_p_plus_route": "-exp(EulerGamma*epsilon)*(mu^2/p^2)^epsilon*Gamma(1+epsilon)*Gamma(1-epsilon)^2/Gamma(2-2epsilon)/(16pi^2) times C4^{-1}_{dot_a dot_b}*(s0^T Chat Gamma_[MNr] s0)*hat_p^r",
        "exact_relation_to_original_scalar_bubble": "-epsilon times the complete scalar bubble",
        "three_finite_parts_plus_route": {"explicit_dimension": str(explicit_epsilon), "parameter_logarithm": str(logarithmic), "cubic_numerator": str(cubic)},
        "regular_gamma_factor_epsilon_coefficients": {str(power): str(value) for power, value in expected.items()},
        "scope": "A genuine nonzero ordinary source tensor. The q=-p specialization proves nonvanishing and supplies every epsilon coefficient there; it does not replace the unrestricted triangle when sewn in a two-loop graph. Original Majorana/colour weights and the full charge matching are separate.",
        "checks": checks, "check_count": len(checks), "all_checks_passed": True,
    }


def main():
    parser = argparse.ArgumentParser(); parser.add_argument("--check", action="store_true")
    args = parser.parse_args(); report = run()
    encoded = json.dumps(report, indent=2)+"\n"; target = Path(__file__).with_suffix(".json")
    if args.check:
        assert target.read_text() == encoded, "Independent ordered-triangle certificate changed"
    else:
        target.write_text(encoded)
    print(json.dumps({"all_checks_passed": True, "check_count": report["check_count"],
                      "finite_plus_route_coefficient": "-1"}), flush=True)


if __name__ == "__main__":
    main()
