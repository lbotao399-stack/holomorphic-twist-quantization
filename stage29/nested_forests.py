#!/usr/bin/env python3
"""All-loop nested DR integrals, open-tensor subtraction, and terminal sewing.

This evaluates a specified scalar nested graph with a passive open Clifford
word. It is not a generated SYM amplitude or a value of Q_n. Subtractions act
on the open word; sewing is performed only after every proper subtraction.
All coefficients are exact. No holomorphic-twist amplitudes are imported.
"""
from __future__ import annotations

import argparse
from functools import lru_cache
import itertools
import json
import math
from pathlib import Path

import sympy as sp

epsilon, L = sp.symbols("epsilon L")


def require_integer(value, minimum, name):
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        raise ValueError(f"{name} must be an integer at least {minimum}")


def exponential_series(logarithm, degree):
    result = {0: sp.Integer(1)}
    for n in range(1, degree + 1):
        result[n] = sp.expand(sum(j * logarithm.get(j, 0) * result[n-j]
                                  for j in range(1, n+1)) / n)
    return result


@lru_cache(maxsize=None, typed=True)
def bare(loops, high=0):
    """Laurent coefficients through epsilon**high of the exact nested graph."""
    require_integer(loops, 1, "loops")
    require_integer(high, 0, "high")
    degree = loops + high
    logarithm = {1: sp.Rational(loops * (loops + 3), 2) - loops * L}
    for k in range(2, degree+1):
        logarithm[k] = (
            sum(sp.Integer(j)**k for j in range(2, loops+2))
            + sp.zeta(k) * ((-sp.Integer(loops))**k + loops + 1
                            - (sp.Integer(loops)+1)**k)
        ) / k
    return {j-loops: sp.expand(v / sp.factorial(loops))
            for j, v in exponential_series(logarithm, degree).items()}


def multiply(left, right, high):
    result = {}
    for a, x in left.items():
        for b, y in right.items():
            if a + b <= high:
                result[a+b] = result.get(a+b, 0) + x*y
    return {k: sp.expand(v) for k, v in result.items() if v != 0}


@lru_cache(maxsize=None, typed=True)
def counterterm(loops):
    return {k: -v for k, v in prepared(loops, 0).items() if k < 0 and v != 0}


@lru_cache(maxsize=None, typed=True)
def prepared(loops, high=0):
    """Sum every proper nested forest before the final minimal subtraction."""
    require_integer(loops, 1, "loops")
    require_integer(high, 0, "high")
    result = dict(bare(loops, high))
    for inner in range(1, loops):
        # The pole of an inner-loop counterterm can consume positive epsilon
        # powers of the entire remaining graph. Keep all of them.
        insertion = multiply(counterterm(inner), bare(loops-inner, high+inner), high)
        for k, value in insertion.items():
            result[k] = result.get(k, 0) + value
    return {k: sp.expand(v) for k, v in sorted(result.items()) if sp.expand(v) != 0}


def sewn_polynomial(rank):
    """One original chain: Gamma^[m1...mr] Gamma_[m1...mr]."""
    require_integer(rank, 0, "rank")
    return sp.expand((-1)**(rank*(rank+1)//2)
                     * sp.prod(-2*epsilon-j for j in range(rank)))


def sewn_finite(loops, rank):
    polynomial = sp.Poly(sewn_polynomial(rank), epsilon)
    coefficients = prepared(loops)
    return sp.expand(sum(c * coefficients.get(-power[0], 0)
                         for power, c in polynomial.terms()))


def independent_bubble_product(loops, high):
    """Expand individual Gamma-function bubbles, without the telescoped formula."""
    degree = loops + high
    factors = []
    rational = sp.Integer(1)
    for j in range(1, loops+1):
        # Gamma(j*e) Gamma(1-j*e) Gamma(1-e) /
        # (Gamma(1+(j-1)*e) Gamma(2-(j+1)*e)).
        rational /= j * epsilon * (1-(j+1)*epsilon)
        factors.extend([(j, 1), (-j, 1), (-1, 1), (j-1, -1), (-j-1, -1)])
    # This comparator uses literal products and truncated Taylor expansion,
    # independently of exponential_series and the collapsed log polynomial.
    gamma_product = sp.Integer(1)
    for slope, power in factors:
        logarithm = sum((-1)**k * sp.zeta(k) * slope**k * power
                        * epsilon**k / k for k in range(2, degree+1))
        exponential = sp.Integer(1)
        term = sp.Integer(1)
        for k in range(1, degree//2+1):
            term = sp.series(term*logarithm/k, epsilon, 0, degree+1).removeO()
            exponential += term
        gamma_product = sp.series(gamma_product*exponential, epsilon, 0,
                                  degree+1).removeO()
    rational_regular = sp.series(rational*epsilon**loops, epsilon, 0,
                                 degree+1).removeO()
    scale = sum((-loops*L*epsilon)**k/sp.factorial(k) for k in range(degree+1))
    complete = sp.series(rational_regular*gamma_product*scale, epsilon, 0,
                         degree+1).removeO().expand()
    return {k-loops: sp.expand(complete.coeff(epsilon,k)) for k in range(degree+1)}


def blade_square_direct(dimension, rank):
    """Literal Clifford multiplication in each ordered distinct-index tuple."""
    total = 0
    for word in itertools.permutations(range(dimension), rank):
        current = list(word)
        sign = 1
        for index in word:
            position = current.index(index)
            sign *= (-1)**(len(current)-position-1) * -1
            current.pop(position)
        assert not current
        total += sign
    return total


def serialized(coefficients):
    return {str(k): str(sp.factor(v)) for k, v in sorted(coefficients.items()) if v != 0}


def certificate():
    checks = {}
    def equal(name, actual, expected):
        checks[name] = sp.expand(actual-expected) == 0
        if not checks[name]:
            raise AssertionError((name, sp.expand(actual-expected)))

    # Independent direct products provide the coefficients needed by Q2/Q3
    # forests, including positive powers of epsilon in the lower integrals.
    for loops, high in ((1, 2), (2, 1), (3, 0)):
        direct = independent_bubble_product(loops, high)
        for power, value in bare(loops, high).items():
            equal(f"individual_bubbles_n{loops}_epsilon{power}", value, direct[power])

    expected = {
        1: {-1: 1},
        2: {-2: -sp.Rational(1,2), -1: sp.Rational(1,2)},
        3: {-3: sp.Rational(1,6), -2: -sp.Rational(1,2), -1: sp.Rational(2,3)},
    }
    for loops, row in expected.items():
        for power, value in row.items():
            equal(f"prepared_n{loops}_pole{power}", prepared(loops)[power], value)
    equal("stage28_two_loop_finite_recovered", prepared(2)[0], L**2/2-3*L+sp.Rational(11,2))
    equal("three_loop_full_scalar_finite", prepared(3)[0],
          -L**3/6+2*L**2-sp.Rational(19,2)*L+17-sp.Rational(2,3)*sp.zeta(3))

    for loops in range(1,7):
        for power, value in counterterm(loops).items():
            equal(f"local_counterterm_n{loops}_pole{power}", sp.diff(value,L), 0)
        equal(f"all_prepared_poles_removed_n{loops}",
              sum((prepared(loops).get(k,0)+counterterm(loops).get(k,0))*epsilon**k
                  for k in range(-loops,0)), 0)
        for rank in range(1,7):
            equal(f"evanescent_finite_is_local_n{loops}_rank{rank}",
                  sp.diff(sewn_finite(loops,rank),L), 0)

    for dimension in range(1,7):
        for rank in range(0,7):
            equal(f"literal_clifford_square_dim{dimension}_rank{rank}",
                  blade_square_direct(dimension,rank),
                  sewn_polynomial(rank).subs(epsilon,-sp.Rational(dimension,2)))
    equal("rank2_two_loop_finite", sewn_finite(2,2), 1)
    equal("rank2_three_loop_finite", sewn_finite(3,2), sp.Rational(2,3))
    equal("rank3_three_loop_same_chain_finite", sewn_finite(3,3), 2)

    # Applying the overall subtraction to the scalar before sewing would
    # erase every one of these finite evanescent terms.
    wrong = sp.limit(sewn_polynomial(2)*prepared(3)[0],epsilon,0)
    equal("premature_overall_scalar_subtraction_returns_zero", wrong, 0)
    equal("premature_subtraction_loses_two_thirds", sewn_finite(3,2)-wrong, sp.Rational(2,3))

    for args in ((0,0), (True,0), (1,-1), (1,0.5)):
        try:
            bare(*args)
        except ValueError:
            checks[f"invalid_input_rejected_{args}"] = True
        else:
            raise AssertionError(args)

    return {
        "scope": "Specified massless nested scalar graph family with passive open Clifford tensor; not a complete original SYM Q_n amplitude.",
        "normalization": "(16*pi^2)^(-n) suppressed; L=log(p^2/mu^2); p^2>0; d=4-2*epsilon.",
        "open_tensor_rule": "Every proper counterterm acts on the complete passive open tensor. Contract the final word before extracting the overall pole.",
        "different_chains": "The same-chain Clifford square here is not a product of constant-spinor bilinears on different chains.",
        "bare_gamma_formula": "exp(n*EulerGamma*epsilon-n*epsilon*L)*Gamma(1+n*epsilon)*Gamma(1-epsilon)^(n+1)/(n!*epsilon^n*Gamma(1-(n+1)*epsilon)*product(1-j*epsilon,j=2..n+1))",
        "prepared_through_three_loops": {str(n):serialized(prepared(n)) for n in range(1,4)},
        "counterterms_through_six_loops": {str(n):serialized(counterterm(n)) for n in range(1,7)},
        "finite_terminal_sewings": {str(n):{str(r):str(sewn_finite(n,r)) for r in range(1,7)} for n in range(1,7)},
        "checks":checks,
        "check_count":len(checks),
        "all_pass":all(checks.values()),
    }


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    report=certificate()
    rendered=json.dumps(report,indent=2,sort_keys=True)+"\n"
    destination=Path(__file__).with_suffix(".json")
    if args.check:
        if not destination.exists() or destination.read_text()!=rendered:
            raise AssertionError("Recorded certificate is missing or differs")
    else:
        destination.write_text(rendered)
    print(f"PASS nested DR forests: {report['check_count']} exact checks")


if __name__ == "__main__":
    main()
