#!/usr/bin/env python3
"""Independent full-dimensional holomorphic moment integral for source connections.

The all-length result is derived by Gaussian integration and beta recurrences.
Finite exact-rank checks are controls, not a fit or an all-rank inference.
No source graph engine or source attachment weights are imported here.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "stage25"))
import conventions as ORIGINAL


def calculate():
    epsilon, logarithm = sp.symbols("epsilon log_p2_over_mu2")
    r = sp.symbols("r", integer=True, nonnegative=True)
    scalar_bubble = (sp.gamma(epsilon) * sp.gamma(1 - epsilon) ** 2
                     / sp.gamma(2 - 2 * epsilon))
    common = (sp.gamma(epsilon) * sp.gamma(r + 1 - epsilon)
              * sp.gamma(1 - epsilon) / sp.gamma(r + 3 - 2 * epsilon))
    shifted_mean = (sp.gamma(epsilon) * sp.gamma(r + 2 - epsilon)
                    * sp.gamma(1 - epsilon) / sp.gamma(r + 3 - 2 * epsilon))
    one_covariance = (sp.gamma(epsilon - 1) * sp.gamma(r + 1 - epsilon)
                      * sp.gamma(2 - epsilon)
                      / (2 * sp.gamma(r + 3 - 2 * epsilon)))
    assert sp.simplify(sp.expand_func(shifted_mean / common)) == r + 1 - epsilon
    assert sp.simplify(sp.expand_func(one_covariance / common)) == -sp.Rational(1, 2)

    # Pairings of any two original +dot derivative directions vanish.
    # All Clifford output rows, including slash(p)'s hatted part, stay open.
    null_pairings = []
    for first in range(2):
        for second in range(2):
            value = sp.simplify(sum(ORIGINAL.SIG[mu][0, first]
                                    * ORIGINAL.SIG[mu][0, second]
                                    for mu in range(4)))
            assert value == 0
            null_pairings.append({"dotted_slots": [first, second], "value": "0"})

    # Ratios to the scalar bubble, obtained independently as parameter moments.
    def scalar_moment(rank):
        return sp.cancel(sp.rf(1 - epsilon, rank) / sp.rf(2 - 2 * epsilon, rank))

    def common_ratio(rank):
        return sp.cancel(sp.rf(1 - epsilon, rank) / sp.rf(2 - 2 * epsilon, rank + 1))

    rows = []
    exchanges = []
    for rank in range(13):
        ratio = common_ratio(rank)
        mean_ratio = sp.cancel((rank + 1 - epsilon) * ratio)
        covariance_ratio = -ratio / 2
        pole_mean = sp.cancel(mean_ratio.subs(epsilon, 0))
        finite_mean = sp.cancel((2 - logarithm) * pole_mean
                                + sp.diff(mean_ratio, epsilon).subs(epsilon, 0))
        pole_covariance = sp.cancel(covariance_ratio.subs(epsilon, 0))
        finite_covariance = sp.cancel((2 - logarithm) * pole_covariance
                                      + sp.diff(covariance_ratio, epsilon).subs(epsilon, 0))
        harmonic = 2 * sp.harmonic(rank + 2) - sp.harmonic(rank)
        assert pole_mean == sp.Rational(1, rank + 2)
        assert sp.expand(finite_mean - (harmonic - logarithm) / (rank + 2)
                         + sp.Rational(1, (rank + 1) * (rank + 2))) == 0
        assert pole_covariance == -sp.Rational(1, 2 * (rank + 1) * (rank + 2))
        assert sp.expand(finite_covariance
                         + (harmonic - logarithm) / (2 * (rank + 1) * (rank + 2))) == 0
        rows.append({
            "derivative_suffix_length": rank,
            "full_meromorphic_ratio_to_scalar_bubble": str(ratio),
            "mean_pole": str(pole_mean), "mean_finite": str(finite_mean),
            "per_index_metric_pole": str(pole_covariance),
            "per_index_metric_finite": str(finite_covariance),
        })

        # Independent exact change of integration variable k -> p-k.
        # The slash(k) term has rank+1; there is a separate scalar moment.
        reverse_mean = sum((-1) ** index * sp.binomial(rank, index)
                           * (scalar_moment(index)
                              - (index + 1 - epsilon) * common_ratio(index))
                           for index in range(rank + 1))
        reverse_metric = sum((-1) ** index * sp.binomial(rank, index)
                             * sp.Rational(index, 2) * common_ratio(index)
                             for index in range(rank + 1))
        assert sp.cancel(reverse_mean - mean_ratio) == 0
        assert sp.cancel(reverse_metric + sp.Rational(rank, 2) * ratio) == 0
        exchanges.append({"length": rank, "mean_residual": "0", "metric_residual": "0"})

    # Explicit rank-two comparison with the separately known ordinary tensor bubble.
    rank_one = common_ratio(1)
    assert sp.cancel(-rank_one / 2 + 1 / (4 * (3 - 2 * epsilon))) == 0
    assert sp.cancel((2 - epsilon) * rank_one - sp.Rational(1, 2)
                     + (1 - epsilon) / (2 * (3 - 2 * epsilon))) == 0
    assert sp.simplify(sp.expand_func(
        shifted_mean.subs(r, 0) / scalar_bubble)) == sp.Rational(1, 2)

    return {
        "scope": "Independent all-length meromorphic bubble tensor; source graph signs and colour weights are separate inputs.",
        "symbolic_all_length_identities": {
            "shifted_mean_divided_by_common_gamma_kernel": "r + 1 - epsilon",
            "one_covariance_divided_by_common_gamma_kernel": "-1/2",
            "maximum_nonzero_covariances": 1,
            "reason": "Every derivative-derivative pairing vanishes; only one derivative can pair with the single open slash.",
        },
        "original_null_pairings": null_pairings,
        "all_length_common_gamma_kernel": str(common),
        "moment_controls": rows,
        "exact_routing_exchange_controls": exchanges,
        "rank_zero_vector_bubble_ratio": "1/2",
        "rank_two_metric_ratio": "-p^2/[4(3-2epsilon)]",
        "rank_two_k_k_minus_p_ratio": "-(1-epsilon)/[2(3-2epsilon)]",
        "full_external_slash_retained": True,
        "dimensional_metric_is_symbolic": True,
        "no_evaluated_external_spinor_state": True,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    target = HERE / "connection_bubble_moments.json"
    data = calculate()
    encoded = json.dumps(data, indent=2, sort_keys=True) + "\n"
    if args.check:
        if not target.exists() or target.read_text() != encoded:
            raise SystemExit("connection bubble moment certificate mismatch")
        print("connection bubble moments: all-length derivation and 13 rank controls passed")
    else:
        target.write_text(encoded)
        print(str(target))


if __name__ == "__main__":
    main()
