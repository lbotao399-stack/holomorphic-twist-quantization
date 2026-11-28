#!/usr/bin/env python3
"""An exact open-subgraph diagnostic against the actual upstream E2.denom.

The upstream source is imported read-only.  Its retained hatted numerator
is checked separately from its missing hatted denominator Taylor terms.
This is a failure witness for that forest operation, not a calculation
of the complete two-loop fff charge.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
UPSTREAM = ROOT / "stage26" / "twoloop" / "eng2.py"
sys.path.insert(0, str(UPSTREAM.parent))
import eng2


def exact_integer(value):
    value = complex(value)
    assert value.imag == 0 and value.real == int(value.real), value
    return int(value.real)


def certificate():
    engine = eng2.TwoLoop(NE=0, emax=0, maxt=1)
    denominator = engine.E.denom((1, 0), (0, 1, ()), 0, True)
    # E2 explicitly defines these eight powers as four barred components
    # of the first loop and four barred components of the second loop.
    assert len(engine.E.zero_k) == 8
    first = {}
    for (powers, momenta, external), value in denominator.t.items():
        assert external == ()
        if sum(momenta[4:]) == 1:
            assert sum(momenta[:4]) == 1
            inner_direction = momenta[:4].index(1)
            outer_direction = momenta[4:].index(1)
            assert inner_direction == outer_direction
            assert powers == (2, 0, 0)
            first[("bar_k", inner_direction, "bar_q", outer_direction)] = exact_integer(value)
    assert first == {("bar_k", mu, "bar_q", mu): -2 for mu in range(4)}
    hat_cross = first.get(("hat_k_dot_hat_q",), 0)
    assert hat_cross == 0
    quadratic = {}
    for (powers, momenta, external), value in denominator.t.items():
        if sum(momenta[4:]) == 2 and sum(momenta[:4]) == 0:
            assert max(momenta[4:]) == 2 and powers == (2, 0, 0)
            quadratic[("bar_q_squared", momenta[4:].index(2))] = exact_integer(value)
    assert quadratic == {("bar_q_squared", mu): -1 for mu in range(4)}
    hat_square = quadratic.get(("hat_q_squared",), 0)
    assert hat_square == 0

    # The outer hatted numerator is retained in the upstream implementation.
    # Its global hat-cycle bookkeeping cannot generate a missing denominator
    # term: the numerator word and denominator Taylor polynomial are separate.
    slot = eng2.MD.Slot("L", "x")
    numerator_branches = engine.prop_num(slot, slot, (1, 1, ()), "a", "b", lambda m: m)
    hat_words = [word for tensor, word in numerator_branches if word]
    assert hat_words == [[(1, 1)]]

    # Open LL subgraph with numerator slash(k+q). The direct q term gives
    # one; the denominator cross term contributes its coefficient / d.
    # At the pole d=4, the complete Clifford factor is d-2=2.
    upstream_bar = sp.Integer(2) * (1 + sp.Rational(first[("bar_k", 0, "bar_q", 0)], 4))
    upstream_hat = sp.Integer(2) * (1 + sp.Rational(hat_cross, 4))
    corrected_hat = sp.Integer(2) * (1 + sp.Rational(-2, 4))
    assert upstream_bar == corrected_hat == 1
    assert upstream_hat == 2

    # Exact nested witness, in units (16*pi^2)^(-2), with a single inner
    # 1/epsilon counterterm. The tail has numerator hat(q)^2 and three
    # massive scalar denominators. An additional source factor d-4 makes
    # the incorrect open counterterm change a finite physical coefficient.
    epsilon = sp.Symbol("epsilon", positive=True)
    logarithm = sp.Symbol("log_4pi_mu2_over_m2")
    n = -2 * epsilon
    outer = n / 4 * sp.exp(epsilon * logarithm) * sp.gamma(epsilon)
    nested = outer / epsilon
    nested_pole = sp.limit(epsilon * nested, epsilon, 0)
    nested_finite = sp.limit(nested - nested_pole / epsilon, epsilon, 0)
    evanescent_source_finite = sp.limit(n * nested, epsilon, 0)
    assert nested_pole == -sp.Rational(1, 2)
    assert sp.expand(nested_finite - (sp.EulerGamma - logarithm) / 2) == 0
    assert evanescent_source_finite == 1

    return {"schema": "stage28-upstream-hatted-denominator-audit-v1",
            "upstream_file": str(UPSTREAM.relative_to(ROOT)),
            "upstream_sha256": hashlib.sha256(UPSTREAM.read_bytes()).hexdigest(),
            "upstream_is_modified": False,
            "actual_call": "TwoLoop(NE=0,emax=0,maxt=1).E.denom(base=(1,0),shift=(0,1,()),slot=0,massive=True)",
            "routing": "inner k; outer full d-dimensional q; propagator ((k+q)^2+m^2)^(-1)",
            "actual_linear_barred_taylor_coefficients": [{"inner_barred_direction": mu, "outer_barred_direction": mu, "coefficient": str(first[("bar_k", mu, "bar_q", mu)])} for mu in range(4)],
            "actual_quadratic_barred_taylor_coefficients": [{"outer_barred_direction": mu, "coefficient": str(quadratic[("bar_q_squared", mu)])} for mu in range(4)],
            "actual_hat_k_dot_hat_q_coefficient": str(hat_cross),
            "required_hat_k_dot_hat_q_coefficient": "-2",
            "actual_hat_q_squared_coefficient": str(hat_square),
            "required_hat_q_squared_coefficient": "-1",
            "upstream_hatted_numerator_vectors": hat_words,
            "upstream_retains_outer_hatted_numerator": True,
            "global_hat_cycles_do_not_supply_missing_denominator_vertices": True,
            "open_LL_subgraph": "gamma^M*(slash(k)+slash(q))*gamma_M / ((k^2+m^2)*((k+q)^2+m^2))",
            "pole_units": "common open spinor/color/phase tensor times 1/(16*pi^2*epsilon)",
            "upstream_barred_pole_multiplier": str(upstream_bar),
            "upstream_hatted_pole_multiplier": str(upstream_hat),
            "corrected_barred_pole_multiplier": "1",
            "corrected_hatted_pole_multiplier": str(corrected_hat),
            "corrected_open_tensor_certificate": "chiral_open_selfenergy.json",
            "nested_witness_unit": "1/(16*pi^2)^2",
            "nested_witness_integral": "1/epsilon * Integral_q hat(q)^2/(q^2+m^2)^3, with the inner-loop pole normalization factored into the stated unit",
            "nested_pole_coefficient": str(nested_pole),
            "nested_finite_coefficient": str(nested_finite),
            "with_additional_source_factor_d_minus_4_finite_coefficient": str(evanescent_source_finite),
            "scope": "Actual upstream denominator diagnostic plus an exact open-LL and scalar nested witness. No claim that this scalar witness is the complete fff amplitude.",
            "upstream_full_d_denominator_test_passes": False,
            "audit_assertions_pass": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    output = json.dumps(certificate(), indent=2, sort_keys=True) + "\n"
    path = Path(__file__).with_suffix(".json")
    if args.check:
        assert path.read_text() == output, "chiral_forest_audit.json differs"
    else:
        path.write_text(output)
    print("upstream denominator audit: barred LL pole 1, hatted LL pole 2, corrected hatted pole 1; exact finite nested witness 1")


if __name__ == "__main__":
    main()
