#!/usr/bin/env python3
"""Independent open-Clifford and differential-Gaussian Delta_ct review.

The implementation does not import two_loop_delta_counterterms.  Cubic
rank-three matrices are constructed by literal antisymmetrization; their
Gaussian averages use the differential heat operator.  Quadratic tensors
are sewn as full 8- and 16-dimensional matrices with open output spinors.
"""
from __future__ import annotations

import argparse
from itertools import permutations, product
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "stage25"))
import conventions as original
from chiral_open_selfenergy import hats


def run():
    checks = {}

    def zero(name, matrix):
        for i in range(matrix.rows):
            for j in range(matrix.cols):
                condition = sp.expand(matrix[i, j]) == 0
                checks[f"{name}_{i}_{j}"] = condition
                if not condition:
                    raise AssertionError((name, i, j, sp.expand(matrix[i, j])))

    transform = sp.Matrix([
        [-sp.Rational(1, 2)*(original.SIG[nu][0, 0]*original.SIG[mu][0, 1]
                            - original.SIG[nu][0, 1]*original.SIG[mu][0, 0])
         for nu in range(4)] for mu in range(4)])
    k = sp.Matrix(sp.symbols("k0:4"))
    p = sp.Matrix(sp.symbols("p0:4"))
    q = p-k
    hk, hq = transform*k, transform*q
    parameter, covariance = sp.symbols("parameter covariance")

    def slash(vector):
        return sum((original.GAMMA[j]*vector[j] for j in range(4)), sp.zeros(4))

    def gamma_antisymmetric(indices):
        answer = sp.zeros(4)
        for permutation in permutations(range(3)):
            sign = (-1)**sum(permutation[i] > permutation[j] for i in range(3) for j in range(i+1, 3))
            answer += sign*original.GAMMA[indices[permutation[0]]]*original.GAMMA[indices[permutation[1]]]*original.GAMMA[indices[permutation[2]]]
        return answer/6

    rank_three = {indices: gamma_antisymmetric(indices) for indices in product(range(4), repeat=3)}
    words = [slash(hk)*k.dot(hq), slash(hk)*q.dot(hq),
             slash(hq)*k.dot(hk), slash(hq)*q.dot(hk),
             hk.dot(hq)*slash(k), hk.dot(hq)*slash(q)]
    words += [sum((rank_three[mu, nu, rho]*hk[mu]*hq[nu]*momentum[rho]
                   for mu, nu, rho in product(range(4), repeat=3)), sp.zeros(4))
              for momentum in (k, q)]
    mean = {k[j]: parameter*p[j] for j in range(4)}
    for basis, word in enumerate(words):
        # Degree <=3: the exact Gaussian average is W(mean) plus
        # covariance/2 times its Laplacian at the same mean.
        def gaussian(value):
            value = sp.expand(value)
            return sp.expand((value+covariance/2*sum(sp.diff(value, coordinate, 2) for coordinate in k))
                             .subs(mean, simultaneous=True))
        zero(f"literal_cubic_basis{basis}_heat_operator", word.applyfunc(gaussian))

    dimensions = []
    for n_hat in (1, 3):
        auxiliary = hats(n_hat)
        size = auxiliary[0].rows
        full_size = 4*size
        gamma = [sp.kronecker_product(matrix, sp.eye(size)) for matrix in original.GAMMA]
        gamma += [sp.kronecker_product(original.G5, matrix) for matrix in auxiliary]
        charge = sp.kronecker_product(original.C4, sp.eye(size))
        row = -charge[0, :]  # original Xi=(-1,0,0,0), source hat state e0
        hat_k = sp.Matrix(sp.symbols(f"hat_k0:{n_hat}"))
        bar_slash = sum((gamma[j]*k[j] for j in range(4)), sp.zeros(full_size))
        hat_slash = sum((gamma[j+4]*hat_k[j] for j in range(n_hat)), sp.zeros(full_size))
        source_k = sum((gamma[j]*hk[j] for j in range(4)), sp.zeros(full_size))
        source_q = sum((gamma[j]*hq[j] for j in range(4)), sp.zeros(full_size))
        quadratic = [source_k*k.dot(k), source_k*hat_k.dot(hat_k),
                     k.dot(hk)*bar_slash, k.dot(hk)*hat_slash,
                     source_k*bar_slash*hat_slash]
        inversion = {coordinate: -coordinate for coordinate in hat_k}
        for basis, vertex in enumerate(quadratic):
            sewn = row*vertex*(bar_slash+hat_slash)*source_q
            even = (sewn+sewn.subs(inversion, simultaneous=True))/2
            zero(f"quadratic_basis{basis}_full_open_hat{n_hat}", even)
        dimensions.append({"hat_dimension": n_hat, "all_open_output_spinors": full_size,
                           "quadratic_basis_entries": 5*full_size})
    return {
        "scope": "Independent verification of the complete local field-part Delta_ct bases in the leading zero-derivative fff -> Lambda,V channel; no assertion about unmatched source/partner contacts",
        "cubic_method": "Literal 1/3! Clifford antisymmetrization and independent differential Gaussian average W(mean)+(covariance/2)*Laplacian W(mean), exact for degree<=3",
        "cubic_full_matrix_entries_checked": 8*16,
        "quadratic_method": "Full open original Xi row, all hatted momentum components, full propagator slash, complete even-hat part retained in actual Clifford matrices; odd part has even scalar denominators",
        "matrix_realizations": dimensions,
        "dimension_dependence": "The separate generic-dimensional tensor-basis proof is in two_loop_delta_counterterms.md; these exact realizations check its open tensor result, not an interpolation assumption",
        "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    options = parser.parse_args()
    data = run()
    content = json.dumps(data, indent=2)+"\n"
    path = Path(__file__).with_suffix(".json")
    if options.check:
        assert path.read_text() == content, "certificate changed"
    else:
        path.write_text(content)
    print(json.dumps({"check_count": data["check_count"], "all_checks_pass": data["all_checks_pass"]}))
