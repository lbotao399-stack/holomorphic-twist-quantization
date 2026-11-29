#!/usr/bin/env python3
"""Every ordered source derivative in the one-Yukawa Laplacian channel.

The original source scalar momentum is p-k and its fermion momentum is k.
The ordinary Ward numerator is combined before angular integration; no
antisymmetric source tensor is dropped before multiplying derivative words.
The original one-Yukawa census and literal Majorana weights are independently
recorded in q3_chiral_pair_derivative.py. This file supplies the all-word
proof, its complete continued scalar kernels, and exact independent checks.
"""
from __future__ import annotations

import argparse
from itertools import product
import hashlib
import json
import math
from pathlib import Path

import sympy as sp

import q3_chiral_pair_derivative as ORIGINAL

HERE = Path(__file__).resolve().parent


def matrix_ward_check(hats, state_number):
    """Keep the original antisymmetric momentum tensor until it cancels."""
    hat = ORIGINAL.OPEN.hats(hats)
    size = hat[0].rows
    state = (sp.eye(size)[:, 0] if state_number == 0 else
             sp.Matrix([sp.Rational(3, 5), sp.Rational(4, 5)]+[0]*(size-2)))
    charge = sp.kronecker_product(ORIGINAL.CV.C4, sp.eye(size))
    gamma = [sp.kronecker_product(g, sp.eye(size)) for g in ORIGINAL.CV.GAMMA]
    gamma += [sp.kronecker_product(ORIGINAL.CV.G5, g) for g in hat]
    left = sp.kronecker_product((sp.eye(4)+ORIGINAL.CV.G5)/2, sp.eye(size))
    right = sp.eye(charge.rows)-left
    plus = sp.kronecker_product(sp.eye(4)[0, :], state.T)
    minus = sp.kronecker_product(sp.eye(4)[1, :], state.T)
    xi = sp.kronecker_product(ORIGINAL.CV.XI4, state)
    entries = 0
    anti = sp.zeros(len(gamma))
    hol = sp.zeros(len(gamma))
    for a, b in product(range(len(gamma)), repeat=2):
        # Q0 of +i s_plus gamma(k) R Psi, divided by i sqrt(2).
        source = -(plus*gamma[a]*right*gamma[b]*xi)[0]
        # The original partner's first momentum is k-p, its second k.
        anti[a, b] = (minus*gamma[a]*right*gamma[b]*charge.inv()*plus.T)[0]
        hol[a, b] = -(minus*gamma[a]*left*gamma[b]*charge.inv()*plus.T)[0]
        reversed_partner = (minus*gamma[b]*right*gamma[a]*charge.inv()*plus.T)[0]
        assert sp.expand(source-reversed_partner) == 0
        expected_hol = int(a == b and a >= 4)
        assert sp.expand(hol[a, b]-expected_hol) == 0
        entries += 2
    for a, b in product(range(len(gamma)), repeat=2):
        expected_anti = -int(a == b and a < 4)
        assert sp.expand((anti[a, b]+anti[b, a])/2-expected_anti) == 0
        entries += 1
    return {"hat_directions": hats, "original_constant_state": state_number,
            "entries_checked": entries,
            "ordinary_antiY_combined_pointwise_numerator": "-bar_k^2",
            "difference_from_original_antiY_breaking": "-k^2; after cancelling its propagator the remaining polynomial tadpole is scaleless for every finite ordered derivative word",
            "original_holY_combined_pointwise_numerator": "hat_k dot(hat_k-hat_p)",
            "antisymmetric_barred_tensor": "retained until exact pointwise cancellation, before any source-word or angular simplification"}


def gaussian(poly, variables):
    result = 0
    for powers, coefficient in sp.Poly(sp.expand(poly), *variables).terms():
        if any(n % 2 for n in powers):
            continue
        result += coefficient*sp.prod(sp.factorial2(n-1) for n in powers)
    return sp.expand(result)


def run():
    checks = {}

    def equal(name, actual, expected):
        value = sp.simplify(actual-expected) == 0
        assert value, (name, actual, expected)
        checks[name] = True

    e, r, s, log = sp.symbols("epsilon r s logarithm")
    # The two actual plus-spinor null directions, in a Euclidean barred frame.
    vectors = (sp.Matrix([1, sp.I, 0, 0]), sp.Matrix([0, 0, 1, sp.I]))
    for a, b in product(range(2), repeat=2):
        equal(f"original_plus_spinor_metric_{a}{b}", (vectors[a].T*vectors[b])[0], 0)
    variables = sp.symbols("ell0:4")
    linear = [sum(v[i]*variables[i] for i in range(4)) for v in vectors]
    for a in range(11):
        for b in range(11-a):
            equal(f"barred_Gaussian_word_{a}_{b}",
                  gaussian(linear[0]**a*linear[1]**b, variables), int(a+b == 0))

    # Entire meromorphic shift identities, not a finite-order epsilon test.
    equal("holomorphic_all_word_translation",
          (r+2-e)/(r+s+4-2*e)+(s+2-e)/(r+s+4-2*e), 1)
    equal("antiholomorphic_hat_all_word_translation",
          (r+1-e)/(r+s+4-2*e)+(s+3-e)/(r+s+4-2*e), 1)
    equal("radial_hat_Gamma_identity",
          sp.expand_func((-e)*sp.gamma(e-1)/sp.gamma(e)), e/(1-e))

    x = sp.symbols("x")
    records = []
    for nr in range(13):
        for ns in range(13-nr):
            common = sp.Rational(math.factorial(nr+1)*math.factorial(ns+1),
                                 math.factorial(nr+ns+3))
            anti_hat = sp.Rational(math.factorial(nr)*math.factorial(ns+2),
                                   math.factorial(nr+ns+3))
            common_integral = sp.integrate(sp.expand(x**(ns+1)*(1-x)**(nr+1)), (x, 0, 1))
            anti_integral = sp.integrate(sp.expand(x**(ns+2)*(1-x)**nr), (x, 0, 1))
            equal(f"independent_common_moment_{nr}_{ns}", common_integral, common)
            equal(f"independent_antiY_hat_moment_{nr}_{ns}", anti_integral, anti_hat)
            equal(f"finite_barred_source_exchange_{nr}_{ns}", common,
                  sp.Rational(math.factorial(ns+1)*math.factorial(nr+1), math.factorial(ns+nr+3)))
            common_log = 2*sp.harmonic(nr+ns+3)-sp.harmonic(nr+1)-sp.harmonic(ns+1)-log
            anti_log = 2*sp.harmonic(nr+ns+3)-sp.harmonic(nr)-sp.harmonic(ns+2)-log
            # Log moments are independently integrated as finite monomial sums.
            expanded = sp.Poly(sp.expand(x**(ns+1)*(1-x)**(nr+1)), x)
            log_x = sum(-coefficient/sp.Integer(power[0]+1)**2 for power, coefficient in expanded.terms())
            expanded_reverse = sp.Poly(sp.expand(x**(nr+1)*(1-x)**(ns+1)), x)
            log_one_minus_x = sum(-coefficient/sp.Integer(power[0]+1)**2 for power, coefficient in expanded_reverse.terms())
            equal(f"independent_common_log_moment_{nr}_{ns}",
                  -log_x-log_one_minus_x-common*log, common*common_log)
            expanded_anti = sp.Poly(sp.expand(x**(ns+2)*(1-x)**nr), x)
            anti_log_x = sum(-coefficient/sp.Integer(power[0]+1)**2 for power, coefficient in expanded_anti.terms())
            expanded_anti_reverse = sp.Poly(sp.expand(x**nr*(1-x)**(ns+2)), x)
            anti_log_one_minus_x = sum(-coefficient/sp.Integer(power[0]+1)**2 for power, coefficient in expanded_anti_reverse.terms())
            equal(f"independent_antiY_hat_log_moment_{nr}_{ns}",
                  -anti_log_x-anti_log_one_minus_x-anti_hat*log, anti_hat*anti_log)
            records.append({"scalar_word_length": nr, "fermion_word_length": ns,
                            "finite_barred_coefficient": str(common),
                            "holomorphic_hat_pole": str(-common),
                            "antiholomorphic_hat_pole": str(anti_hat),
                            "holomorphic_hat_finite": str(sp.expand(common*(1-common_log))),
                            "antiholomorphic_hat_finite": str(sp.expand(common+anti_hat*anti_log))})
    # Exact zero-word comparison with the independent original bubble.
    denominator = 2*(3-2*e)
    beta_ratio = (1-e)/denominator
    equal("zero_word_hol_barred", beta_ratio*e/(1-e), e/denominator)
    equal("zero_word_hol_hat", beta_ratio*(e/(1-e)-1), (2*e-1)/denominator)
    equal("zero_word_anti_barred", beta_ratio*e/(1-e), e/denominator)
    equal("zero_word_anti_hat", beta_ratio*(e/(1-e)+(2-e)/(1-e)), 2/denominator)
    equal("zero_word_hol_hat_finite", sp.sympify(records[0]["holomorphic_hat_finite"]), log/6-sp.Rational(1, 9))
    equal("zero_word_anti_hat_finite", sp.sympify(records[0]["antiholomorphic_hat_finite"]), sp.Rational(8, 9)-log/3)

    replays = [matrix_ward_check(hats, state) for hats, state in product((1, 3), (0, 1))]
    return {"schema": "stage30-all-word-one-Yukawa-Laplacian-v1",
            "scope": "one loop, g=0, exactly one holomorphic or antiholomorphic Yukawa coupling, zero mass degree, one scalar output, arbitrary finite ordered plus-spinor derivative words. No assertion about other coupling, field or mass sectors.",
            "source": "(partial_(+dot a_1)...partial_(+dot a_r) phi^i)*(partial_(+dot b_1)...partial_(+dot b_s)(psi_+^j+i sqrt(2)barF-antifield^j))",
            "full_exact_kernel_common": "i sqrt(2) exp(EulerGamma*epsilon)/(16pi^2)*(mu^2/p^2)^epsilon*Gamma(epsilon)*Gamma(r+2-epsilon)*Gamma(s+2-epsilon)/Gamma(r+s+4-2epsilon) times all source-ordered external i p_(+dot a) and i p_(+dot b)",
            "full_exact_kernel_holomorphic": "y_ijk*[epsilon*p^2/(1-epsilon)-hat_p^2]*phi^k",
            "full_exact_kernel_antiholomorphic": "bar_y^{ijk}*[epsilon*p^2/(1-epsilon)+(s+2-epsilon)*hat_p^2/(r+1-epsilon)]*barphi_k",
            "finite_barred_coordinate_result": "-i sqrt(2)(r+1)!(s+1)!/[16pi^2(r+s+3)!] times all source-ordered external partial_(+dot a), partial_(+dot b) applied to [y_ijk bar-partial^2 phi^k+bar_y^{ijk}bar-partial^2 barphi_k]",
            "universal_Gaussian_proof": "Every contracted pair of barred loop derivatives has sigma_(+dot a) dot sigma_(+dot b)=0. There is no mixed barred/hatted metric. Combine the original source Ward numerator first; no antisymmetric barred tensor is discarded separately. The only surviving source word is (1-x)^r*x^s times the ordered external momenta. The hatted radial moment is epsilon*Gamma(epsilon)*[x(1-x)p^2]^(1-epsilon)/(1-epsilon).",
            "all_positive_epsilon_terms": "retained by the complete Gamma-function kernels; the pole/finite tables do not replace them inside other graphs",
            "source_ordinary_Ward_matrix_replays": replays,
            "original_graph_certificate_sha256": hashlib.sha256((HERE/"q3_chiral_pair_derivative.json").read_bytes()).hexdigest(),
            "moment_records": records, "checks": checks,
            "check_count": len(checks),
            "original_pointwise_matrix_entries": sum(row["entries_checked"] for row in replays),
            "all_checks_passed": True}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = run()
    text = json.dumps(result, sort_keys=True, indent=2)+"\n"
    path = Path(__file__).with_suffix(".json")
    if args.check:
        assert path.read_text() == text, "All-word Laplacian certificate changed"
    else:
        path.write_text(text)
    print(json.dumps({"all_checks_passed": True, "checks": result["check_count"],
                      "pointwise_matrix_entries": result["original_pointwise_matrix_entries"],
                      "ordered_length_pairs": len(result["moment_records"])}))


if __name__ == "__main__":
    main()
