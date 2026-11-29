#!/usr/bin/env python3
"""Independent beta-integral and Clifford-basis review of the source family."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage25"))
import conventions as CV

e, L = sp.symbols("epsilon log_p2_over_mu2")


def trunc(expr, degree):
    return sp.series(expr, e, 0, degree + 1).removeO().expand()


def normalized_gamma(slope, degree):
    """Taylor coefficients of exp(EulerGamma*slope*e)*Gamma(1+slope*e).

    Only degrees zero through three are needed; this literal polynomial is
    independent of the author's logarithm/exponential recurrence.
    """
    if not 0 <= degree <= 3:
        raise ValueError(degree)
    return trunc(1 + sp.zeta(2) * slope**2 * e**2 / 2
                 - sp.zeta(3) * slope**3 * e**3 / 3, degree)


def metric_regular(r, degree):
    """Four*(r+1)*e^(r+1) times the uncontracted r-bubble metric term."""
    rational = (2 * (1-e)**(r+1)
                / ((1-2*e)**r * (1+r*e) * (2-(r+2)*e) * (1-(r+2)*e)))
    gamma = (normalized_gamma(1, degree)**r * normalized_gamma(-1, degree)**(2*r+1)
             * normalized_gamma(r+1, degree) * normalized_gamma(-r-1, degree)
             / (normalized_gamma(-2, degree)**r * normalized_gamma(r, degree)
                * normalized_gamma(-r-2, degree)))
    scale = sum((-(r+1)*e*L)**j / sp.factorial(j) for j in range(degree+1))
    return trunc(trunc(rational, degree) * trunc(gamma, degree) * scale, degree)


def reviewed_coefficients(n):
    metric = 0
    momentum = 0
    for r in range(n):
        forest = (-1)**(n-1-r) * sp.binomial(n-1, r)
        regular = metric_regular(r, n)
        metric += forest * regular / (4 * (r+1))
        # This exact tensor ratio follows from the two independent beta moments.
        momentum += forest * trunc(regular * 2 * (r+1)*e * (1-(r+1)*e) / (1-e), n) / (4*(r+1))
    return {
        "metric": {str(j-n): str(sp.factor(sp.expand(metric).coeff(e, j))) for j in range(n+1)},
        "momentum": {str(j-n): str(sp.factor(sp.expand(momentum).coeff(e, j))) for j in range(n+1)},
    }


def clifford_basis():
    hats = [-sp.I * sp.Matrix([[0, 1], [1, 0]]), -sp.I * sp.diag(1, -1)]
    bars = [sp.kronecker_product(g, sp.eye(2)) for g in CV.GAMMA]
    hat_gamma = [sp.kronecker_product(CV.G5, h) for h in hats]
    all_gamma = bars + hat_gamma
    full = sum((sp.kronecker_product(a*b, a*b) for a in all_gamma for b in all_gamma), sp.zeros(64))
    regular_bar = sum((sp.kronecker_product(a*b, a*b) for a in bars for b in bars), sp.zeros(64))
    regular_mixed = 2 * sum((sp.kronecker_product(a*b, a*b) for a in bars for b in hat_gamma), sp.zeros(64))
    regular_rank_two = sum((sp.kronecker_product((a*b-b*a)/2, (a*b-b*a)/2)
                            for a in hat_gamma for b in hat_gamma), sp.zeros(64))
    assert full - regular_bar - regular_mixed - regular_rank_two == 2 * sp.eye(64)
    return {"all_open_tensor_entries": 4096, "formal_scalar_factor": "number of hatted directions = -2*epsilon",
            "independent_nonterminal_matrix_identity": True}


def report():
    independent = {str(n): reviewed_coefficients(n) for n in range(1, 4)}
    expected_three = {
        "metric": {-3: sp.Rational(1,12), -2: sp.Rational(1,24), -1: -sp.Rational(1,16),
                   0: -L**3/12+3*L**2/8-9*L/8+sp.Rational(91,96)+sp.zeta(3)/6},
        "momentum": {-3: 0, -2: 0, -1: 0, 0: L**2/2-L/2+sp.Rational(3,4)},
    }
    checks = {}
    for tensor, values in expected_three.items():
        for power, expected in values.items():
            actual = sp.sympify(independent["3"][tensor][str(power)])
            checks[f"three_loop_{tensor}_{power}"] = sp.expand(actual-expected) == 0
    checks["ordinary_one_loop_metric_pole"] = sp.sympify(independent["1"]["metric"]["-1"]) == sp.Rational(1,4)
    checks["strict_scalar_finite"] = -2*sp.sympify(independent["3"]["metric"]["-1"]) == sp.Rational(1,8)
    for n in range(1,4):
        for power in range(-n,0):
            checks[f"local_metric_n{n}_power{power}"] = sp.diff(sp.sympify(independent[str(n)]["metric"][str(power)]),L) == 0
            checks[f"no_direction_pole_n{n}_power{power}"] = sp.sympify(independent[str(n)]["momentum"][str(power)]) == 0
    basis = clifford_basis()
    checks["full_open_clifford_basis"] = basis["independent_nonterminal_matrix_identity"]
    if not all(checks.values()):
        raise AssertionError({k:v for k,v in checks.items() if not v})
    return {"scope":"Independent literal Gamma-polynomial and full tensor-basis review; no claim of complete Q_3.",
            "independent_coefficients": independent, "clifford_basis": basis,
            "checks": checks, "check_count":len(checks), "all_pass":True}


def main():
    parser=argparse.ArgumentParser(); parser.add_argument("--check",action="store_true"); args=parser.parse_args()
    out=report(); text=json.dumps(out,indent=2,sort_keys=True)+"\n"; path=Path(__file__).with_suffix(".json")
    if args.check:
        if not path.exists() or path.read_text()!=text: raise AssertionError("Review certificate differs.")
    else: path.write_text(text)
    print(f"PASS: {out['check_count']} independent checks; complete open tensor basis.")


if __name__=="__main__": main()
