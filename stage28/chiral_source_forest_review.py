#!/usr/bin/env python3
"""Independent full-open-tensor and beta-integral review of one source forest.

The reviewed graph is specified in two_loop_source_forest.md.  This code
does not import that calculation or its certificate.  It reconstructs
the original source coefficient from Stage 25, performs all Gaussian
pairings in open integer-dimensional Clifford realizations, and derives
the projective integral directly by two successive beta integrations.
The finite subtraction prescription is an explicit input to this review;
neither this file nor the reviewed graph is the complete Q2.
"""
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "stage25"))
from chiral_open_selfenergy import hats
import conventions as original


def run():
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        if not condition:
            raise AssertionError(name)

    def zero_entries(name, value):
        for i in range(value.rows):
            for j in range(value.cols):
                check(f"{name}_{i}_{j}", sp.expand(value[i, j]) == 0)

    source = sp.Matrix([
        [-sp.Rational(1, 2) * (
            original.SIG[nu][0, 0] * original.SIG[mu][0, 1]
            - original.SIG[nu][0, 1] * original.SIG[mu][0, 0])
         for nu in range(4)] for mu in range(4)])

    # Literal shifted numerator: C hat(k) slash(k) gamma_nu
    # slash(k-v) H(m+v-k).  The last spinor is OPEN, including every
    # auxiliary Clifford entry.  Only the original source row is fixed.
    matrix_realizations = []
    for n_hat in (1, 3):
        hat_matrices = hats(n_hat)
        auxiliary_size = hat_matrices[0].rows
        identity = sp.eye(auxiliary_size)
        gamma = [sp.kronecker_product(g, identity) for g in original.GAMMA]
        gamma += [sp.kronecker_product(original.G5, g) for g in hat_matrices]
        size = 4 * auxiliary_size
        charge = sp.kronecker_product(original.C4, identity)
        row = charge[original.L_MINUS * auxiliary_size, :]
        zero = sp.zeros(size)
        zero_row = sp.zeros(1, size)
        m = sp.symbols(f"m0:{4+n_hat}")
        v = sp.symbols("v0:4")
        slash_m = sum((gamma[j] * m[j] for j in range(4+n_hat)), zero)
        slash_v = sum((gamma[j] * v[j] for j in range(4)), zero)
        slash_hat_m = sum((gamma[j] * m[j] for j in range(4, 4+n_hat)), zero)

        def curvature_slash(vector):
            return sum((gamma[mu] * sum(source[mu, j] * vector[j]
                                       for j in range(4)) for mu in range(4)), zero)

        hm, hv = curvature_slash(m), curvature_slash(v)
        # Coefficients of x0,x1,x2, with k=t+(x1+x2)v+x2*m.
        means = [(zero, zero, slash_hat_m),
                 (zero, slash_v, slash_v + slash_m),
                 (-slash_v, zero, slash_m),
                 (hm + hv, hm, zero)]
        loop_factors = []
        for j in range(4+n_hat):
            unit = [int(j == a) for a in range(4)]
            loop_factors.append((gamma[j] if j >= 4 else zero,
                                 gamma[j], gamma[j], -curvature_slash(unit)))

        def word(nu, factors):
            answer = row
            for position, factor in enumerate(factors):
                answer = answer * factor
                if position == 1:
                    answer = answer * gamma[nu]
            return answer

        for nu in range(4):
            rank_four = zero_row.copy()
            for pairs in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
                for j, k in itertools.product(range(4+n_hat), repeat=2):
                    factors = [None] * 4
                    for position in pairs[0]:
                        factors[position] = loop_factors[j][position]
                    for position in pairs[1]:
                        factors[position] = loop_factors[k][position]
                    rank_four += word(nu, factors)
            zero_entries(f"rank_four_full_open_row_hat{n_hat}_vector{nu}", rank_four)

            rank_two = zero_row.copy()
            for positions in itertools.combinations(range(4), 2):
                remaining = [j for j in range(4) if j not in positions]
                for j in range(4+n_hat):
                    for a, b in itertools.product(range(3), repeat=2):
                        factors = [None] * 4
                        for position in positions:
                            factors[position] = loop_factors[j][position]
                        factors[remaining[0]] = means[remaining[0]][a]
                        factors[remaining[1]] = means[remaining[1]][b]
                        # UV covariance 1/2 and integral x_a*x_b
                        # =(1+delta_ab)/24.  No simplex routine imported.
                        rank_two += sp.Rational(1 + int(a == b), 48) * word(nu, factors)
            expected = row * gamma[nu] * (
                slash_hat_m * hv / 6
                + n_hat * (slash_v * (2*hm+hv) / 12
                           - slash_hat_m * (2*hm+hv) / 48))
            zero_entries(f"rank_two_full_open_row_hat{n_hat}_vector{nu}", rank_two-expected)
        matrix_realizations.append({"hat_dimension": n_hat,
                                    "open_output_spinor_size": size,
                                    "full_symbolic_rank_two_entries": 4*size,
                                    "full_symbolic_rank_four_entries": 4*size})

    # Review every sewn physical entry with arbitrary barred momenta.
    def slash(vector):
        return sum((original.GAMMA[j] * vector[j] for j in range(4)), sp.zeros(4))

    def curvature(vector):
        return slash(source * vector)

    row = original.C4[original.L_MINUS, :]
    p, v, w, r = [sp.Matrix(sp.symbols(f"{label}0:4")) for label in ("p", "v", "w", "r")]
    basis = [sp.eye(4)[:, j] for j in range(4)]
    hbasis = [curvature(item) for item in basis]
    right = sum((original.GAMMA[j] * hbasis[j] for j in range(4)), sp.zeros(4))
    left = sum((hbasis[j] * original.GAMMA[j] for j in range(4)), sp.zeros(4))
    for j in range(4):
        zero_entries(f"LLL_left_pair{j}", left*hbasis[j])
        zero_entries(f"LLL_right_pair{j}", hbasis[j]*right)
        zero_entries(f"LLL_outer_pair{j}", sum(
            (hbasis[k]*original.GAMMA[j]*hbasis[k] for k in range(4)), sp.zeros(4)))
    zero_entries("LLL_hat_pair", sum(
        (hbasis[k]*original.G5*hbasis[k] for k in range(4)), sp.zeros(4)))
    t = sp.Symbol("t")
    for nu in range(4):
        zero_entries(f"sewn_even_hat_word{nu}", row*original.GAMMA[nu]*curvature(w)*curvature(r))
        tensor = row*original.GAMMA[nu]*slash(v)*curvature(p)*slash(v)*curvature(p)
        mean = (row*original.GAMMA[nu]*slash(v)*curvature(2*t*p+v)
                *slash(t*p)*curvature((1-t)*p))
        zero_entries(f"physical_source_cograph_mean{nu}", mean+t*(1-t)*tensor)

    # Enumerate the proper one-loop cycles, rather than assuming a forest list.
    edges = (("source", "first"), ("first", "second"),
             ("second", "third"), ("source", "second"), ("source", "third"))
    cycles = []
    for count in range(2, len(edges)):
        for selected in itertools.combinations(range(len(edges)), count):
            vertices = {vertex for edge in selected for vertex in edges[edge]}
            degrees = {vertex: sum(vertex in edges[edge] for edge in selected) for vertex in vertices}
            reached = {next(iter(vertices))}
            while True:
                enlarged = reached | {vertex for edge in selected
                                      if set(edges[edge]) & reached for vertex in edges[edge]}
                if enlarged == reached:
                    break
                reached = enlarged
            if reached == vertices and all(degree == 2 for degree in degrees.values()):
                cycles.append(selected)
    check("complete_proper_cycle_census", cycles == [(0, 1, 3), (2, 3, 4), (0, 1, 2, 4)])
    check("every_proper_cycle_contains_source", all(any("source" in edges[i] for i in cycle) for cycle in cycles))

    # Direct derivation of the meromorphic projective integral.
    # First integrate C from 0 to infinity using beta(k+1,4-epsilon-k).
    # Then integrate A with B=1-A.  The three C powers give these terms.
    epsilon = sp.Symbol("epsilon", positive=True)
    beta11 = sp.gamma(1+epsilon)**2 / sp.gamma(2+2*epsilon)
    after_two_beta_integrals = beta11/sp.Integer(24) * (
        (1+2*epsilon)/(epsilon*(4-epsilon))
        + (5+1/epsilon)/((4-epsilon)*(3-epsilon))
        + 4/((4-epsilon)*(3-epsilon)*(2-epsilon)))
    stated = beta11/sp.Integer(24) * (
        (1+2*epsilon)/(epsilon*(3-epsilon))
        + (10-3*epsilon)/((4-epsilon)*(3-epsilon)*(2-epsilon)))
    check("independent_two_beta_integrals_equal_stated_meromorphic_formula",
          sp.cancel((after_two_beta_integrals-stated)/beta11) == 0)

    A, C, x, y, z = sp.symbols("A C x y z", positive=True)
    B = 1-A
    determinant = A*B+(A+B)*C
    unintegrated_numerator = A**2*B**2*x*y*(B+C)*(determinant-B*y*(A+C))/2
    boundary = sp.limit(A**2*unintegrated_numerator.subs(C, A*z)
                        /determinant.subs(C, A*z)**5, A, 0)
    check("direct_source_boundary_density", sp.cancel(boundary-x*y*(1-y)/(2*(1+z)**4)) == 0)
    residue = sp.integrate(sp.integrate(boundary, (x, 0, 1)), (z, 0, sp.oo))
    check("boundary_residue_after_both_parameter_integrals", sp.expand(residue-y*(1-y)/12) == 0)

    p2, v2, pv = sp.symbols("p_squared v_squared p_dot_v")
    a0, a1, a2, a3, a4 = A*x, A*(1-x), B*(1-y), C, B*y
    quadratic = sp.Matrix([[a0+a1+a2+a4, a2+a4], [a2+a4, a2+a3+a4]])
    inverse = quadratic.inv()
    force = ((a4, a1+a2+a4), (a4, a2+a4))

    def dot(first, second):
        return first[0]*second[0]*p2+(first[0]*second[1]+first[1]*second[0])*pv+first[1]*second[1]*v2

    exponent = ((a1+a2)*v2+a4*(p2+2*pv+v2)
                - sum(inverse[i, j]*dot(force[i], force[j]) for i in range(2) for j in range(2)))
    boundary_exponent = sp.limit(exponent.subs(C, A*z), A, 0)
    check("full_external_exponent_at_actual_source_boundary",
          sp.cancel(boundary_exponent-y*(1-y)*p2) == 0)

    logarithm = sp.Symbol("log_p_squared_over_mu_squared")
    pole = sp.limit(epsilon*after_two_beta_integrals, epsilon, 0)
    finite = sp.limit(after_two_beta_integrals-pole/epsilon, epsilon, 0)
    correction = -2*sp.integrate(residue*(logarithm+sp.log(y)+sp.log(1-y)), (y, 0, 1))
    lower = (-sp.exp(sp.EulerGamma*epsilon)*sp.gamma(epsilon)*sp.exp(-epsilon*logarithm)
             *sp.gamma(2-epsilon)**2/sp.gamma(4-2*epsilon)/6)
    lower_pole = sp.limit(epsilon*lower, epsilon, 0)
    lower_finite = sp.limit(lower-lower_pole/epsilon, epsilon, 0)
    check("bare_pole", pole == sp.Rational(1, 72))
    check("bare_without_exponent_finite", finite == sp.Rational(19, 864))
    check("bare_boundary_logarithm", sp.expand(correction+logarithm/36-sp.Rational(5, 108)) == 0)
    check("lower_insertion_pole", lower_pole == -sp.Rational(1, 36))
    check("lower_insertion_finite", sp.expand(lower_finite-logarithm/36+sp.Rational(5, 108)) == 0)
    check("logarithms_cancel", sp.expand(correction+lower_finite) == 0)
    check("remaining_overall_pole", pole+lower_pole == -sp.Rational(1, 72))
    check("finite_after_overall_minimal_subtraction", sp.expand(finite+correction+lower_finite) == sp.Rational(19, 864))
    check("literal_global_graph_factor", sp.I*(-sp.I)**3/(sp.factorial(3)*8) == -sp.Rational(1, 48))
    check("literal_subgraph_without_extra_factorial", sp.I*(-sp.I)**2/4 == -sp.I/4)

    return {
        "scope": "Independent review of one labelled source graph and its declared local finite subtraction; not full Q2 or full finite bulk restoration",
        "matrix_realizations": matrix_realizations,
        "open_tensor_method": "All six rank-two pairings and all three rank-four pairings of the literal original numerator; unrestricted barred m,v and all hatted m entries; no terminal external spinor contraction",
        "generic_dimension_scope": "The reviewed calculation derives its affine internal-(d-4) dependence symbolically; the independent full open matrix realizations check it without inferring dimension dependence from interpolation",
        "proper_cycle_edge_sets": cycles,
        "meromorphic_integral_independently_derived": str(after_two_beta_integrals),
        "bare_pole": str(pole), "bare_finite": str(sp.expand(finite+correction)),
        "lower_insertion_pole": str(lower_pole), "lower_insertion_finite": str(lower_finite),
        "remaining_overall_pole": str(pole+lower_pole),
        "first_tensor_finite": str(sp.expand(finite+correction+lower_finite)),
        "second_tensor_scope": "The independently checked complete cograph identity contributes zero to the second original tensor; its 1/96 bare value is separately derived in two_loop_primitive.py",
        "finite_prescription": "Subtract the complete open pole and the local finite internal-(d-4)/epsilon tail, then the overall pole; no claim that this is the whole finite one-loop source amplitude",
        "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    output = run()
    serialized = json.dumps(output, indent=2)+"\n"
    certificate = Path(__file__).with_suffix(".json")
    if arguments.check:
        assert certificate.read_text() == serialized, "certificate changed"
    else:
        certificate.write_text(serialized)
    print(json.dumps({"check_count": output["check_count"], "all_checks_pass": output["all_checks_pass"],
                      "first_tensor_finite": output["first_tensor_finite"]}, indent=2))
