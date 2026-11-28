#!/usr/bin/env python3
"""Independent angular and free-word review of the remaining matter pairs.

Derive the eight original cubic mass-word angular factors from the two
anticommuting barred/hatted loop slashes. Prove the flavour identities in
the free associative algebra, rather than testing finite flavour matrices.
This review does not replace the original graph census or radial matching.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent


def add(*polynomials):
    result = defaultdict(Fraction)
    for polynomial in polynomials:
        for word, coefficient in polynomial.items():
            result[word] += coefficient
    return {word: value for word, value in result.items() if value}


def multiply(*polynomials):
    result = {(): Fraction(1)}
    for polynomial in polynomials:
        result = add(*[{left+right: a*b}
                       for left, a in result.items()
                       for right, b in polynomial.items()])
    return result


def scale(polynomial, coefficient):
    return {word: value*coefficient for word, value in polynomial.items() if value*coefficient}


def derivative(polynomial):
    return add(*[{word[:position]+("y",)+word[position+1:]: value}
                 for word, value in polynomial.items()
                 for position, letter in enumerate(word) if letter == "holomorphic"])


def run():
    e, barred, hatted = sp.symbols("epsilon barred_squared hatted_squared", positive=True)
    # This faithful two-generator calculation represents only the loop
    # slash algebra; the original endpoint charge-conjugation entry is +1.
    gamma_bar = sp.sqrt(barred)*sp.Matrix([[0, 1], [-1, 0]])
    gamma_hat = sp.I*sp.sqrt(hatted)*sp.diag(1, -1)
    gamma5 = sp.diag(1, -1)
    slash = gamma_bar+gamma_hat
    original_chirality = {"holomorphic": (sp.eye(2)+gamma5)/2,
                          "antiholomorphic": (sp.eye(2)-gamma5)/2}
    checks = {}

    def equal(name, actual, expected):
        valid = sp.simplify(actual-expected) == 0
        assert valid, (name, actual, expected)
        checks[name] = True

    assert gamma_bar**2 == -barred*sp.eye(2)
    assert gamma_hat**2 == -hatted*sp.eye(2)
    assert gamma_bar*gamma_hat+gamma_hat*gamma_bar == sp.zeros(2)
    assert gamma5*gamma_bar+gamma_bar*gamma5 == sp.zeros(2)
    assert gamma5*gamma_hat-gamma_hat*gamma5 == sp.zeros(2)
    denominator = (4-2*e)*(6-2*e)
    moments = {(2, 0): 24/denominator,
               (1, 1): -8*e/denominator,
               (0, 2): (-2*e)*(2-2*e)/denominator}
    records = []
    finite_words = {}
    for word in product(original_chirality, repeat=3):
        matrix = slash*original_chirality[word[0]]*slash*original_chirality[word[1]]*slash*original_chirality[word[2]]*slash
        numerator = sp.expand((-1)**word.count("antiholomorphic")*matrix[0, 0])
        angular = sum(coefficient*moments[powers]
                      for powers, coefficient in sp.Poly(numerator, barred, hatted).terms())
        pole = sp.simplify(angular.subs(e, 0))
        finite = sp.simplify(sp.diff(angular, e).subs(e, 0))
        expected_pole = int(word == ("antiholomorphic", "holomorphic", "antiholomorphic"))
        expected_finite = (sp.Rational(-1, 6) if word == ("holomorphic",)*3 else
                           sp.Rational(5, 6) if expected_pole else sp.Rational(1, 3))
        equal("pole_"+"_".join(word), pole, expected_pole)
        equal("finite_angular_"+"_".join(word), finite, expected_finite)
        finite_words[word] = Fraction(int(sp.numer(finite)), int(sp.denom(finite)))
        records.append({"ordered_original_mass_vertices": word,
                        "original_slash_numerator": str(numerator),
                        "all_epsilon_angular_factor": str(sp.factor(angular)),
                        "ordinary_pole_coefficient": str(pole),
                        "finite_dimensional_angular_coefficient": str(finite)})

    hol = {("holomorphic",): Fraction(1)}
    anti = {("antiholomorphic",): Fraction(1)}
    yukawa = {("y",): Fraction(1)}
    both = add(hol, anti)
    compact = scale(add(scale(multiply(both, both, both), 2),
                        scale(multiply(hol, hol, hol), -3),
                        scale(multiply(anti, hol, anti), 3)), Fraction(1, 6))
    assert compact == finite_words
    checks["universal_free_word_scalar_identity"] = True
    original_partner = scale(multiply(both, yukawa, anti), Fraction(1, 2))
    mixed = add(scale(derivative(finite_words), -1), original_partner)
    left_right = add(scale(multiply(hol, hol), 3), scale(multiply(both, both), -2))
    factored_mixed = scale(add(multiply(left_right, yukawa),
                               multiply(yukawa, left_right),
                               multiply(add(hol, scale(anti, -2)), yukawa, both)), Fraction(1, 6))
    assert factored_mixed == mixed
    checks["universal_free_word_mixed_fermion_identity"] = True
    assert not add(derivative(finite_words), mixed, scale(original_partner, -1))
    checks["universal_offshell_source_partner_nilpotence_polynomial"] = True
    assert {word[::-1]: coefficient for word, coefficient in finite_words.items()} == finite_words
    checks["ordinary_Majorana_covariance_flavour_transpose"] = True

    # Exact radial negative control. A pole-carrying ordinary word's
    # standalone finite integral is not its angular epsilon coefficient.
    radial_multiplier = (3-e)*(2-e)/6
    central_angular = 24/denominator
    equal("common_mass_replacement_radial_factor", central_angular*radial_multiplier, 1)
    equal("standalone_central_finite_angular_radial_cancellation",
          sp.diff(central_angular*radial_multiplier, e).subs(e, 0), 0)
    equal("raw_evanescent_numerator_ignores_finite_radial_shift",
          sp.diff((e/(1-e))*(1+e*sp.Symbol("arbitrary_radial_finite")), e).subs(e, 0), 1)
    return {"schema": "stage30-independent-remaining-pairs-angular-free-word-review-v1",
            "checks": checks, "check_count": len(checks), "all_checks_passed": True,
            "eight_original_cubic_words": records,
            "universal_mixed_fermion_words": [{"ordered_original_vertices": word, "coefficient": str(value)} for word, value in sorted(mixed.items())],
            "identity_method": "Exact free associative words. No finite flavour representation or special commuting masses are used to prove the scalar, mixed-fermion, transpose or nilpotence identities.",
            "radial_scope": "The +5/6 coefficient is an angular dimensional residue. The common radial pole/finite term in the ordinary covariance must be matched with the actual scalar/auxiliary partner before recovering a source operation. For k^4/(k^2+M^2)^4 its radial multiplier cancels the entire central angular factor. This does not change the independent original action-breaking result, whose primitive numerator is evanescent before radial integration.",
            "boundary": "Independent angular and universal flavour-algebra review only. The original graph census, actual auxiliary partners, derivative outputs and physical-current matching are not recomputed here."}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    report = run()
    text = json.dumps(report, indent=2, sort_keys=True)+"\n"
    path = Path(__file__).with_suffix(".json")
    if args.check:
        assert path.read_text() == text, "Independent remaining-pair review changed"
    else:
        path.write_text(text)
    print(json.dumps({"all_checks_passed": True, "checks": report["check_count"],
                      "cubic_words": len(report["eight_original_cubic_words"]),
                      "universal_mixed_words": len(report["universal_mixed_fermion_words"])}))


if __name__ == "__main__":
    main()
