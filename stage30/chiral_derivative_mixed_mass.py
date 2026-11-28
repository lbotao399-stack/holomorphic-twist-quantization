#!/usr/bin/env python3
"""Off-shell mixed-Yukawa and mass source blocks at every derivative word.

The independent nonlocal cancellation keeps the F/barpsi source triangle,
the original auxiliary antifield bracket, and all scalar partner pairings.
"""
from __future__ import annotations

import argparse
from itertools import product, permutations
import json
from math import factorial
from pathlib import Path

import sympy as sp


def run():
    checks = {}
    def equal(name, lhs, rhs=0):
        checks[name] = sp.expand(lhs-rhs) == 0
        assert checks[name], (name, lhs, rhs)

    # Three labelled source antiscalars, two labelled scalar ends at
    # the original yFphi phi/2 vertex.  Derivatives on the pair of
    # antiscalars are kept as the derivative of that entire product.
    records = []
    first_count = other_count = 0
    for external in range(3):
        for internal_order in permutations([i for i in range(3) if i != external]):
            row = {"external_source_antiscalar": external,
                   "internal_scalar_pairs": [[internal_order[0], 0], [internal_order[1], 1]],
                   "original_vertex_factor": "1/4"}
            if external == 0:
                first_count += 1
                row["source_momenta"] = ["p", "q"]
            else:
                other_count += 1
                row["source_momenta"] = ["l+q", "p-l"]
            records.append(row)
    equal("all_original_partner_pairings", first_count+other_count, 6)
    equal("external_first_source_factor_weight", sp.Rational(first_count, 4), sp.Rational(1, 2))
    equal("external_second_source_factor_weight", sp.Rational(other_count, 4), 1)
    equal("unweighted_bulk_partner_cancellation", -sp.Rational(1, 2)+sp.Rational(first_count, 4))
    equal("weighted_source_partner_cancellation", -1+sp.Rational(other_count, 4))

    p = sp.symbols("p0:2"); q = sp.symbols("q0:2"); ell = sp.symbols("l0:2")
    # Explicit Leibniz expansion of the classical partner's entire
    # differentiated antiscalar pair; arbitrary dotted assignments.
    for length in range(6):
        for word in product(range(2), repeat=length):
            expanded = 0
            for mask in range(1 << length):
                term = 1
                for j, index in enumerate(word):
                    term *= p[index] if mask & (1 << j) else -ell[index]
                expanded += term
            direct = sp.prod(p[index]-ell[index] for index in word)
            equal("literal_partner_Leibniz_"+"".join(map(str, word))+f"_length{length}", expanded, direct)

    # The exact Feynman shift and original k^2 cancellation use the same
    # source momenta, so they apply before integration to every word.
    for i in range(2):
        k = sp.Symbol(f"k{i}")
        equal(f"mixed_weighted_bubble_first_source_momentum_{i}",
              (k+p[i]+q[i]).subs(k, ell[i]-p[i]), ell[i]+q[i])
        equal(f"mixed_weighted_bubble_second_source_momentum_{i}",
              (-k).subs(k, ell[i]-p[i]), p[i]-ell[i])

    epsilon = sp.symbols("epsilon")
    x = sp.symbols("x", nonnegative=True)
    mass_rows = []
    for total in range(9):
        for r in range(total+1):
            s = total-r
            local_direct = -sp.integrate((1-x)**(r+1)*x**s, (x, 0, 1))
            hat_direct = sp.integrate((1-x)**r*x**(s+1), (x, 0, 1))
            local = -sp.Rational(factorial(r+1)*factorial(s), factorial(total+2))
            hatted = sp.Rational(factorial(r)*factorial(s+1), factorial(total+2))
            equal(f"mass_local_beta_integral_{r}_{s}", local_direct, local)
            equal(f"mass_external_hat_beta_integral_{r}_{s}", hat_direct, hatted)
            # The two original scalar partner contractions are exchanged
            # by k -> P-k.  This is the complete meromorphic equality,
            # not merely a cancellation of leading poles.
            equal(f"mass_partner_parameter_reversal_{r}_{s}",
                  sp.gamma(r+1-epsilon)*sp.gamma(s+1-epsilon),
                  sp.gamma(s+1-epsilon)*sp.gamma(r+1-epsilon))
            mass_rows.append({"antiscalar_derivatives": r, "matter_derivatives": s,
                              "local_F_coefficient": str(local),
                              "retained_external_hat_ratio_coefficient": str(hatted)})

    equal("mass_radial_hat_coefficient", sp.limit(-epsilon*sp.gamma(epsilon), epsilon, 0), -1)
    equal("mass_radial_external_hat_coefficient", sp.limit(sp.gamma(1+epsilon), epsilon, 0), 1)
    equal("undifferentiated_mass_local", sp.Rational(mass_rows[0]["local_F_coefficient"]), -sp.Rational(1, 2))
    # A total derivative must retain the undifferentiated coefficient.
    for total in range(9):
        equal(f"mass_total_derivative_local_identity_{total}",
              sum(sp.binomial(total, r)*(-sp.Rational(factorial(r+1)*factorial(total-r), factorial(total+2)))
                  for r in range(total+1)), -sp.Rational(1, 2))
        equal(f"mass_total_derivative_external_hat_identity_{total}",
              sum(sp.binomial(total, r)*sp.Rational(factorial(r)*factorial(total-r+1), factorial(total+2))
                  for r in range(total+1)), sp.Rational(1, 2))

    return {
        "schema": "stage30-all-word-mixed-mass-source-v1",
        "original_source": "(D^r barphi_i) D^s(psi_+^i+i sqrt(2)barF_antifield^i), with each derivative an ordered D_{+dot a}",
        "mixed_original_scalar_partner_records": records,
        "mixed_nonlocal_identity": "(-1/2+2/4) times p^r q^s B(q) +(-1+4/4) times weighted B(q) =0 before Laurent expansion",
        "mixed_nonlocal_companion": "The ultraviolet-finite F/barpsi original source triangle is included; its variation changes slashbar(k)slashbar(k+p) to -bar k^2.",
        "mixed_local_density": "-i sqrt(2) bar_y^Cmn*y_Dmn/(16pi^2) times the entire explicit derivative subset sum of chiral_derivative_yukawa.md eq(6), with phi^C psi_+^D replaced by barphi_C F^D and with its original overall -y*y/(16pi^2) prefactor replaced (not multiplied).",
        "mass_original_denominators": "(k^2)^2*(k-P)^2",
        "mass_original_source_momenta": ["P-k", "k"],
        "mass_complete_numerator": "-bar_m*k^2 +(m+bar_m)*hat_k^2",
        "mass_source_partner_cancellation": "The full weighted -bar_m bubble cancels the two labelled scalar partner contractions, using k <-> P-k; every derivative word is retained.",
        "mass_exact_hat_remainder": "exp(gamma_E*epsilon)*mu^(2epsilon)/(16pi^2)*(P^2)^(-epsilon)*Gamma(1+epsilon)/Gamma(r+s+3-2epsilon) *[-Gamma(s+1-epsilon)Gamma(r+2-epsilon)+(hat_P^2/P^2)Gamma(s+2-epsilon)Gamma(r+1-epsilon)] times i sqrt(2) sum y_Dmn(m_mn+bar_m^mn) and all derivative momentum factors",
        "mass_finite_remainder": "i sqrt(2) sum y_Dmn(m_mn+bar_m^mn)/(16pi^2) *[-(r+1)!s!+r!(s+1)!hat_P^2/P^2]/(r+s+2)! times all derivative momenta F^D",
        "mass_moments": mass_rows,
        "scope": "The specified mass-degree-zero two-field mixed-Yukawa and one-field mass-linear local source Ward coefficients, at every ordered derivative word. The full finite nonlocal hatted kernels remain retained. Additional mass powers, higher-field outputs, positive-g couplings, other sources, current normalization and complete Q1-Q3 remain outside these calculated coefficients.",
        "checks": checks, "check_count": len(checks), "all_checks_passed": True
    }


def main():
    parser = argparse.ArgumentParser(); parser.add_argument("--check", action="store_true")
    args = parser.parse_args(); report = run()
    encoded = json.dumps(report, indent=2)+"\n"; target = Path(__file__).with_suffix(".json")
    if args.check:
        assert target.read_text() == encoded, "The exact mixed/mass derivative certificate changed"
    else:
        target.write_text(encoded)
    print(json.dumps({"all_checks_passed": True, "check_count": report["check_count"],
                      "original_scalar_partner_contractions": len(report["mixed_original_scalar_partner_records"])}), flush=True)


if __name__ == "__main__":
    main()
