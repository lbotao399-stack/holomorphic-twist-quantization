#!/usr/bin/env python3
"""All-word ordinary g barred-gaugino pair gate with open hat momentum.

Holomorphic source derivatives multiply only barred loop coordinates.
The complete numerator vanishes after the independent hatted Gaussian
average, while every barred loop coordinate is still symbolic. Therefore
every finite ordered derivative word is covered by the same identity.
"""
from __future__ import annotations

import argparse
from itertools import product
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage28"))
sys.path.insert(0, str(ROOT / "stage25"))
import conventions as CV
from chiral_open_selfenergy import hats


def certificate():
    checks, records = {}, []

    def check(name, truth):
        checks[name] = bool(truth)
        assert truth, name

    def zero(name, matrix):
        check(name, matrix.applyfunc(sp.expand) == sp.zeros(matrix.rows, matrix.cols))

    parameter, covariance = sp.symbols("parameter hatted_covariance")
    bar_k = sp.symbols("bar_k0:4")
    bar_p = sp.symbols("bar_p0:4")
    for count in (1, 3):
        hs = hats(count)
        size = hs[0].rows
        gamma = [sp.kronecker_product(g, sp.eye(size)) for g in CV.GAMMA]
        gamma += [sp.kronecker_product(CV.G5, g) for g in hs]
        charge = sp.kronecker_product(CV.C4, sp.eye(size))
        w = sp.Matrix(sp.symbols("state0:" + str(size)))
        endpoint = sp.Matrix.hstack(*(sp.kronecker_product(sp.eye(4)[:, 2 + a], w) for a in range(2)))
        centered = sp.symbols("hat_centered0:" + str(count))
        hat_p = sp.symbols("hat_p0:" + str(count))
        k = [*bar_k, *(centered[j] + parameter * hat_p[j] for j in range(count))]
        q = [*(bar_k[j] - bar_p[j] for j in range(4)),
             *(centered[j] - (1 - parameter) * hat_p[j] for j in range(count))]
        empty = sp.zeros(4 * size)
        sk = sum((gamma[j] * k[j] for j in range(4 + count)), empty)
        sq = sum((gamma[j] * q[j] for j in range(4 + count)), empty)

        def hat_average(expression):
            result = 0
            for powers, coefficient in sp.Poly(sp.expand(expression), *centered).terms():
                if sum(powers) == 0:
                    result += coefficient
                elif sum(powers) == 2 and 2 in powers:
                    result += coefficient * covariance
                else:
                    assert sum(powers) in (1, 2)
            return sp.expand(result)

        nonzero_before = 0
        for mu in range(4 + count):
            numerator = (endpoint.T * sk * gamma[mu] * sq * charge.inv() * endpoint).applyfunc(sp.expand)
            nonzero_before += sum(value != 0 for value in numerator)
            averaged = numerator.applyfunc(hat_average)
            zero(f"all_barred_loop_coordinates_unintegrated_hat_average_{count}_{mu}", averaged)
            if mu < 4:
                zero(f"barred_vector_numerator_pointwise_zero_{count}_{mu}", numerator)
            records.append({"hat_dimension": count, "vector_index": mu,
                            "numerator_before_hat_average": [[str(v) for v in row] for row in numerator.tolist()],
                            "complete_hat_average": [[str(v) for v in row] for row in averaged.tolist()]})
        if count == 3:
            check("unintegrated_rank_three_counterexample_retained", nonzero_before > 0)
        # Original g-order source-connection diagrams have one source
        # propagator. This tensor is zero before its integral, regardless
        # of every numerator momentum polynomial from ordered derivatives.
        zero(f"every_covariant_connection_tadpole_numerator_{count}", endpoint.T * sk * charge.inv() * endpoint)
        xi_row = sp.kronecker_product(CV.XI4.T * CV.C4, w.T)
        zero(f"rigid_gauge_antifield_source_endpoint_{count}", xi_row * charge.inv() * endpoint)

        pslash = sum((hs[j] * hat_p[j] for j in range(count)), sp.zeros(size))
        for mu in range(count):
            zero(f"literal_conditional_hat_covariance_identity_{count}_{mu}",
                 sum((g * hs[mu] * g for g in hs), sp.zeros(size)) - (count - 2) * hs[mu])
            zero(f"literal_equal_vector_hat_mean_identity_{count}_{mu}",
                 pslash * hs[mu] * pslash
                 - (sum(p*p for p in hat_p) * hs[mu] - 2 * hat_p[mu] * pslash))
    return {"scope": "complete meromorphic ordinary one-loop g insertion of every ordered D_(+dot a) word on a barred-gaugino pair, into one vector or the corresponding gauge-antifield/rigid-mixing output",
            "arbitrary_barred_and_hatted_external_momenta": True,
            "barred_loop_coordinates_averaged": False,
            "proof_for_all_derivative_orders": "the hatted Gaussian average is zero as a polynomial in every still-unintegrated barred loop coordinate; every source holomorphic derivative multiplier is independent of the centered hatted coordinates",
            "covariant_connection_completion": "every original source-only single-fermion contraction has an identically zero complete spinor numerator",
            "original_Majorana_attachments": "each ordered attachment has the same zero before any colour sum",
            "source_polynomial_derivatives_reordered": False,
            "result": "0 before the barred integral, Feynman parameter integral and Laurent expansion",
            "not_claimed": "the complete two-loop ordinary classical-partner insertion or the complete physical Q2",
            "complete_tensor_records": records,
            "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    value = certificate()
    path = Path(__file__).with_suffix(".json")
    text = json.dumps(value, indent=2, sort_keys=True) + "\n"
    if args.check:
        assert path.read_text() == text
    else:
        path.write_text(text)
    print(json.dumps({"check_count": value["check_count"], "all_checks_pass": value["all_checks_pass"]}))
