#!/usr/bin/env python3
"""Original Delta0 tensor f*f*f two-loop field-part family.

The original Majorana Fierz tensor is sewn through both ordinary
gaugino-gluon vertices. The three species skeletons have 288 labelled
attachments. All original external gaugino entries remain. The complete
bare Gaussian numerator vanishes at every Schwinger parameter, not only
after an on-shell restriction. A nonzero open-hat numerator is retained
until its odd Gaussian integral is taken.

This certificate is one Ward-identity graph family, not full Q2.
Finite bulk/source restoring insertions and the other E-source families
are independent required terms. No heat-kernel coefficient is imported.
"""
from functools import lru_cache
from math import factorial
from pathlib import Path
from itertools import combinations, permutations
import json
import sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage25"))
import conventions as cv

checks = {}


def check(name, value):
    checks[name] = bool(value)
    if not value:
        raise AssertionError(name)


def zero_matrix(name, value):
    for row in range(value.rows):
        for col in range(value.cols):
            check(f"{name}_{row}_{col}", sp.expand(value[row, col]) == 0)


def slash(vector):
    return sum((vector[mu] * cv.GAMMA[mu] for mu in range(4)), sp.zeros(4))


@lru_cache(None)
def pairings(indices):
    if not indices:
        return (((), 1),)
    out = []
    for j in range(1, len(indices)):
        for rest, sign in pairings(indices[1:j] + indices[j + 1:]):
            out.append((((indices[0], indices[j]),) + rest, (-1) ** (j - 1) * sign))
    return tuple(out)


def main():
    p = sp.symbols("p0:4")
    k = sp.symbols("k0:4")
    q = sp.symbols("q0:4")
    mean_k, mean_q, cov_kk, cov_qq, cov_kq, dhat = sp.symbols(
        "mean_k mean_q cov_kk cov_qq cov_kq d_minus_four")
    # This is the complete original linear f_{++} source tensor, with
    # derivative -> i p and the manuscript prefactor i/2.
    source_tensor = sp.Matrix([
        [-sp.Rational(1, 2) * (cv.SIG[nu][0, 0] * cv.SIG[mu][0, 1]
                              - cv.SIG[nu][0, 1] * cv.SIG[mu][0, 0])
         for nu in range(4)] for mu in range(4)])
    H = lambda vector: source_tensor * sp.Matrix(vector)
    Hq, Hp, Hpq = H(q), H(p), H([p[i] - q[i] for i in range(4)])
    zero_matrix("original_source_tensor_antisymmetric", source_tensor + source_tensor.T)
    zero_matrix("original_source_tensor_square_zero", source_tensor * source_tensor)
    check("original_source_transverse", sp.expand((Hq.T * sp.Matrix(q))[0]) == 0)
    check("two_source_vectors_null", sp.expand((Hq.T * Hpq)[0]) == 0)

    # The nested Delta0+gg bubble has transverse numerator
    # (q^2 gamma_N - q_N slash q). Its q_N term vanishes against H_N(q).
    nested_bar = cv.XI4.T * cv.C4 * slash(Hq) * slash(q) * slash(Hpq)
    nested_hat = cv.XI4.T * cv.C4 * slash(Hq) * cv.G5 * slash(Hpq)
    zero_matrix("nested_complete_bar_spinor", nested_bar)
    check("nested_open_hat_word_is_nonzero", any(sp.expand(v) != 0 for v in nested_hat))
    # The displayed nonzero row multiplies q_hat^m Gamma_m. All remaining
    # factors are even in the hatted integration variables, so its full
    # outer integral vanishes by oddness, with no early word deletion.
    for index in range(4):
        check("nested_hat_odd_coefficient_" + str(index),
              sp.expand(nested_hat[index]).free_symbols <= set(p + q))

    # The source subtriangle's UV Taylor numerator: H(r) CF + CF H(s).
    # Its leading cubic loop numerator vanishes pointwise because H(k)
    # is null and transverse. Both linear Taylor terms also vanish.
    contracted_source = sum((source_tensor[mu, nu] * cv.GAMMA[nu] * cv.GAMMA[mu]
                             for mu in range(4) for nu in range(4)), sp.zeros(4))
    zero_matrix("source_subtriangle_left_UV_coefficient", slash(Hp) * contracted_source)
    zero_matrix("source_subtriangle_right_UV_coefficient", contracted_source * slash(Hp))
    zero_matrix("source_subtriangle_leading_numerator", slash(Hq) * slash(q) * slash(Hq))

    # Exact spinor checks of the proposed E_f*f nested shortcut. The
    # complete inner integral has only these three structures, including
    # its open hatted external momentum; all three original rows vanish.
    source_row = cv.C4[cv.L_MINUS, :]
    zero_matrix("Ef_f_inner_H_row", source_row * slash(Hp))
    zero_matrix("Ef_f_inner_hat_CF_row", source_row * cv.G5 * contracted_source)
    zero_matrix("Ef_f_inner_hat_q_H_row", source_row * cv.G5 * slash(p) * slash(Hp))

    # Primitive skeleton: k^2 (k+q)^2 (k+p)^2 q^2 (p-q)^2.
    # Fierz sewing of the original Delta0 tensor leaves the vector part
    # of slash(k) slash(H(q)) slash(k+q) slash(H(p-q)) slash(k+p), plus
    # its rank-five word. The vector part is built from all fifteen
    # six-gamma pairings, with the first index the test vector.
    h, j, t = sp.symbols("h j t")
    kk, kq, kp, qp = sp.symbols("kk kq kp qp")
    dots = {(1, 2): h, (1, 3): kk + kq, (1, 4): j, (1, 5): kk + kp,
            (2, 3): h, (2, 4): 0, (2, 5): h + t,
            (3, 4): j - t, (3, 5): kk + kq + kp + qp, (4, 5): j - t}
    vector_coefficients = {a: sp.Integer(0) for a in range(1, 6)}
    for matching, sign in pairings(tuple(range(6))):
        remaining_vector = matching[0][1]
        value = sign
        for a, b in matching[1:]:
            value *= dots[min(a, b), max(a, b)]
        vector_coefficients[remaining_vector] += value
    vector_coefficients = {a: sp.expand(value) for a, value in vector_coefficients.items()}
    values = {h: (sp.Matrix(k).T * Hq)[0],
              j: (sp.Matrix(k).T * Hpq)[0], t: (sp.Matrix(p).T * Hq)[0],
              kk: sum(v ** 2 for v in k), kq: sum(k[i] * q[i] for i in range(4)),
              kp: sum(k[i] * p[i] for i in range(4)), qp: sum(q[i] * p[i] for i in range(4))}
    vectors = {1: sp.Matrix(k), 2: Hq, 3: sp.Matrix([k[i] + q[i] for i in range(4)]),
               4: Hpq, 5: sp.Matrix([k[i] + p[i] for i in range(4)])}
    four_vector = sum((vector_coefficients[a].subs(values) * vectors[a] for a in range(1, 6)), sp.zeros(4, 1))
    for seed in range(1, 10):
        sub = {symbol: sp.Rational(((index + 2) * seed) % 11 - 5, index % 3 + 1)
               for index, symbol in enumerate(k + q + p)}
        vv = [vectors[a].subs(sub) for a in range(1, 6)]
        chain = sp.prod([slash(v) for v in vv])
        # sp.prod starts at scalar 1, which preserves exact Matrix multiplication.
        reverse = sp.prod([slash(v) for v in reversed(vv)])
        zero_matrix("independent_full_gamma_chain_seed" + str(seed),
                    chain + reverse - 2 * slash(four_vector.subs(sub)))

    # The only hatted scalar products in this vector numerator are
    # k_hat^2 and k_hat dot q_hat. Means are four-dimensional, and their
    # complete Gaussian values are (d-4)*cov_kk and (d-4)*cov_kq.
    values[kk] += dhat * cov_kk
    values[kq] += dhat * cov_kq
    full_vector = sum((vector_coefficients[a].subs(values) * vectors[a] for a in range(1, 6)), sp.zeros(4, 1))
    polynomials = [sp.Poly(sp.expand(value), *k, *q) for value in full_vector]

    @lru_cache(None)
    def moment(a, b, axis):
        answer = sp.Integer(0)
        for aa in range(a // 2 + 1):
            for bb in range(b // 2 + 1):
                for ab in range(min(a - 2 * aa, b - 2 * bb) + 1):
                    na, nb = a - 2 * aa - ab, b - 2 * bb - ab
                    multiplicity = sp.Rational(factorial(a) * factorial(b),
                        factorial(na) * factorial(nb) * 2 ** (aa + bb)
                        * factorial(aa) * factorial(bb) * factorial(ab))
                    answer += (multiplicity * cov_kk ** aa * cov_qq ** bb * cov_kq ** ab
                               * (mean_k * p[axis]) ** na * (mean_q * p[axis]) ** nb)
        return sp.expand(answer)

    integrated_vector = []
    for component, numerator in enumerate(polynomials):
        answer = sp.expand(sum(value * sp.prod(moment(exponents[a], exponents[a + 4], a) for a in range(4))
                               for exponents, value in numerator.terms()))
        check("full_two_loop_Gaussian_vector_" + str(component), answer == 0)
        integrated_vector.append(str(answer))
    # The vector coefficients of a free hatted gamma multiply k_hat or
    # q_hat with coefficients depending only on barred variables. Thus
    # their Gaussian hatted moment is odd. Check this on the full scalar
    # coefficients before invoking that Gaussian parity identity.
    hat_vector_k = vector_coefficients[1] + vector_coefficients[3] + vector_coefficients[5]
    hat_vector_q = vector_coefficients[3]
    check("primitive_hat_k_coefficient_has_no_hat_scalar_product", not hat_vector_k.has(kk, kq, kp, qp))
    check("primitive_hat_q_coefficient_has_no_hat_scalar_product", not hat_vector_q.has(kk, kq, kp, qp))

    # Explicit rank-five tensor components. One hat is odd. Two hats
    # pair only on the same coordinate, and the antisymmetry gives zero.
    # Three hats vanish already because k,k+q,k+p span only two hat
    # directions; with four hats both H columns occupy a single bar row.
    kh = sp.symbols("khat0:4")
    qh = sp.symbols("qhat0:4")
    rank_five_rows = []
    for hat_count in range(1, 5):
        for bar_axes in combinations(range(4), 5 - hat_count):
            # Subtract column1 from columns3/5, and add column2 to
            # column4: these determinant-preserving operations make
            # the hat rank manifest and avoid huge symbolic divisions.
            matrix_rows = [[k[a], Hq[a], q[a], Hp[a], p[a]] for a in bar_axes]
            matrix_rows += [[kh[a], 0, qh[a], 0, 0] for a in range(hat_count)]
            determinant = sp.Integer(0)
            for permutation in permutations(range(5)):
                entries = [matrix_rows[row][permutation[row]] for row in range(5)]
                if any(entry == 0 for entry in entries):
                    continue
                sign = (-1) ** sum(permutation[i] > permutation[j] for i in range(5) for j in range(i + 1, 5))
                determinant += sign * sp.prod(entries)
            determinant5 = sp.Poly(sp.expand(determinant), *kh, *qh)
            integrated = sp.Integer(0)
            for exponents, value in determinant5.terms():
                expectation = sp.Integer(1)
                for axis in range(4):
                    aa, bb = exponents[axis], exponents[axis + 4]
                    if (aa + bb) % 2:
                        expectation = 0
                        break
                    if aa + bb == 0:
                        continue
                    if (aa, bb) == (2, 0):
                        expectation *= cov_kk
                    elif (aa, bb) == (0, 2):
                        expectation *= cov_qq
                    elif (aa, bb) == (1, 1):
                        expectation *= cov_kq
                    else:
                        raise AssertionError((hat_count, aa, bb))
                integrated += value * expectation
            check("complete_rank_five_hat_Gaussian_" + str((hat_count, bar_axes)), sp.expand(integrated) == 0)
            rank_five_rows.append({"hat_count": hat_count, "bar_axes": list(bar_axes),
                                   "full_tensor_component": str(determinant5.as_expr()),
                                   "complete_hat_Gaussian_result": str(sp.expand(integrated))})

    alpha = sp.symbols("alpha0:5", positive=True)
    quadratic = sp.Matrix([[alpha[0] + alpha[1] + alpha[2], alpha[1]],
                           [alpha[1], alpha[1] + alpha[3] + alpha[4]]])
    shift = quadratic.inv() * sp.Matrix([-alpha[2], alpha[4]])
    covariance = quadratic.inv() / 2
    check("primitive_Schwinger_inverse_exact", (quadratic * quadratic.inv() - sp.eye(2)).applyfunc(sp.simplify).is_zero_matrix)

    output = {
        "scope": "Original Delta0 tensor f*f*f field-part two-loop Lambda,V family: exact bare Gaussian cancellation; complete physical Q2 not claimed",
        "source_tensor_from_manuscript": [[str(v) for v in source_tensor.row(i)] for i in range(4)],
        "nested_denominators_after_transversality": ["k^2", "(k-q)^2", "q^2", "(q-p)^2"],
        "nested_bar_output_all_four_original_spinors": [str(sp.expand(v)) for v in nested_bar],
        "nested_open_hat_output_before_odd_integration": [str(sp.factor(v)) for v in nested_hat],
        "nested_hat_word_retained": "q_hat^m Gamma_m; its outer Gaussian moment is odd, not discarded as a four-dimensional subgraph",
        "primitive_denominators": ["k^2", "(k+q)^2", "(k+p)^2", "q^2", "(p-q)^2"],
        "primitive_vector_part": {str(a): str(v) for a, v in vector_coefficients.items()},
        "primitive_vector_dictionary": {"h": "k dot H(q)", "j": "k dot H(p-q)", "t": "p dot H(q)",
                                         "kk": "k^2 including hats", "kq": "k dot q including hats", "kp": "k dot p", "qp": "q dot p"},
        "primitive_vectors_in_order": ["k", "H(q)", "k+q", "H(p-q)", "k+p"],
        "full_original_bar_vector_polynomials": [str(sp.expand(value.as_expr())) for value in polynomials],
        "full_original_bar_monomial_counts": [len(value.terms()) for value in polynomials],
        "complete_Gaussian_vector_result": integrated_vector,
        "primitive_rank_five_result": "0 only after complete Gaussian contraction: odd hats vanish, two hats contract antisymmetric indices, five barred indices vanish identically",
        "primitive_rank_five_component_certificate": rank_five_rows,
        "Gaussian_parameters": {"mean_k": "mean_k*p", "mean_q": "mean_q*p",
                                "cov_kk": "cov_kk*delta_MN", "cov_qq": "cov_qq*delta_MN", "cov_kq": "cov_kq*delta_MN"},
        "primitive_Schwinger_quadratic": [[str(v) for v in quadratic.row(i)] for i in range(2)],
        "primitive_Schwinger_mean_coefficients": [str(sp.factor(v)) for v in shift],
        "primitive_Schwinger_covariance": [[str(sp.factor(v)) for v in covariance.row(i)] for i in range(2)],
        "proper_source_subtriangle_UV_tensor": [[str(v) for v in contracted_source.row(i)] for i in range(4)],
        "forest_boundary": "The complete physical Ward coefficient also requires all one-loop finite restoring/source insertions and the full original antifield sector. This file certifies the bare Delta0 family and explicit vanishing source UV tensors, not the other graph families.",
        "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks,
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({"check_count": len(checks), "all_checks_pass": all(checks.values()),
                      "primitive_full_component_monomials": output["full_original_bar_monomial_counts"],
                      "primitive_Gaussian_result": integrated_vector,
                      "nested_hat_numerator_retained": any(sp.expand(v) != 0 for v in nested_hat)}, indent=2))


if __name__ == "__main__":
    main()
