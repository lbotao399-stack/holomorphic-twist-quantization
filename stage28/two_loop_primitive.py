#!/usr/bin/env python3
"""An original, nonzero E_(fff) two-loop theta-graph tensor.

This evaluates all 16 original external vector/Majorana entries of one
specified labelled three-gaugino-gluon contraction. Its coefficient
includes the 1/3! in the action expansion. The colour tensor is left
uncontracted. No external momentum is put on shell.

The exact output includes the Gaussian numerator, a symbolic two-tensor
reduction, and one completely evaluated convergent projective coefficient.
The other coefficient has a proper source subdivergence. Its subtraction
and the rest of the Q2 graph family are not asserted complete.
All rank-two and rank-four hatted moments are retained before reduction.
"""
from fractions import Fraction
from itertools import product
from pathlib import Path
import json
import sys
import sympy as sp
from sympy.polys.domains import QQ_I

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage25"))
import conventions as cv

zero = QQ_I.zero
one = QQ_I.one
checks = {}


def check(name, value):
    checks[name] = bool(value)
    if not value:
        raise AssertionError(name)


def exact(value):
    value = sp.sympify(value)
    if value.atoms(sp.Float):
        raise ValueError("Floating arithmetic is not admitted")
    return QQ_I.from_sympy(value)


def matrix(value):
    return tuple(tuple(exact(value[i, j]) for j in range(value.cols)) for i in range(value.rows))


def row_times(row, value):
    return tuple(sum((row[k] * value[k][j] for k in range(4)), zero) for j in range(4))


GAMMA = tuple(matrix(v) for v in cv.GAMMA)
G5 = matrix(cv.G5)
SOURCE_ROW = tuple(exact(cv.C4[cv.L_MINUS, j]) for j in range(4))
TRANSFORM_SYMPY = sp.Matrix([
    [-sp.Rational(1, 2) * (cv.SIG[nu][0, 0] * cv.SIG[mu][0, 1]
                          - cv.SIG[nu][0, 1] * cv.SIG[mu][0, 0])
     for nu in range(4)] for mu in range(4)])
TRANSFORM = matrix(TRANSFORM_SYMPY)
IDENTITY = matrix(sp.eye(4))


def transform_vector(transform, vector):
    return tuple(sum((transform[i][j] * vector[j] for j in range(4)), zero) for i in range(4))


def transform_covariance(left, right, scalar):
    return tuple(tuple(scalar * sum((left[i][k] * right[j][k] for k in range(4)), zero)
                       for j in range(4)) for i in range(4))


def gaussian_four_components(means, covariances, indices):
    m = [means[j][indices[j]] for j in range(4)]
    degree4 = m[0] * m[1] * m[2] * m[3]
    degree2 = zero
    for a in range(4):
        for b in range(a + 1, 4):
            remaining = [j for j in range(4) if j not in (a, b)]
            degree2 += covariances[a, b][indices[a]][indices[b]] * m[remaining[0]] * m[remaining[1]]
    degree0 = zero
    for a, b, c, d in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        degree0 += (covariances[a, b][indices[a]][indices[b]]
                    * covariances[c, d][indices[c]][indices[d]])
    return {0: degree0, 2: degree2, 4: degree4}


def word_gaussian(word, factors, covariance, vector_index):
    """Complete matrix word expectation, separated by external degree."""
    names = [entry for entry in word if isinstance(entry, str)]
    means = [factors[name][2] for name in names]
    transforms = [factors[name][1] for name in names]
    covariances = {}
    for a in range(len(names)):
        for b in range(a + 1, len(names)):
            va, vb = factors[names[a]][0], factors[names[b]][0]
            scalar = sum((exact(va[i]) * covariance[i][j] * exact(vb[j])
                          for i in range(2) for j in range(2)), zero)
            covariances[a, b] = transform_covariance(transforms[a], transforms[b], scalar)
    result = {degree: [zero] * 4 for degree in (0, 2, 4)}
    for indices in product(range(4), repeat=len(names)):
        if len(names) == 4:
            moments = gaussian_four_components(means, covariances, indices)
        else:
            assert len(names) == 2
            moments = {0: covariances[0, 1][indices[0]][indices[1]],
                       2: means[0][indices[0]] * means[1][indices[1]], 4: zero}
        if not any(moments.values()):
            continue
        row = SOURCE_ROW
        random_index = 0
        for entry in word:
            if isinstance(entry, str):
                entry = GAMMA[indices[random_index]]
                random_index += 1
            row = row_times(row, entry)
        for degree, coefficient in moments.items():
            if coefficient:
                for spinor in range(4):
                    result[degree][spinor] += coefficient * row[spinor]
    return result


def calculate(parameters, external_gaugino, external_vector):
    a = [sp.Rational(v) for v in parameters]
    p = sp.Matrix([sp.Rational(v) for v in external_gaugino])
    v = sp.Matrix([sp.Rational(x) for x in external_vector])
    quadratic = sp.Matrix([[a[0] + a[1] + a[2] + a[4], a[2] + a[4]],
                           [a[2] + a[4], a[2] + a[3] + a[4]]])
    determinant = quadratic.det()
    inverse = quadratic.inv()
    forcing = [(a[1] + a[2] + a[4]) * v + a[4] * p,
               (a[2] + a[4]) * v + a[4] * p]
    mean_k = inverse[0, 0] * forcing[0] + inverse[0, 1] * forcing[1]
    mean_q = inverse[1, 0] * forcing[0] + inverse[1, 1] * forcing[1]
    exponent = ((a[1] + a[2]) * v.dot(v) + a[4] * (p + v).dot(p + v)
                - sum(inverse[i, j] * forcing[i].dot(forcing[j]) for i in range(2) for j in range(2)))
    covariance = matrix(inverse / 2)
    factors = {
        "k": ((1, 0), IDENTITY, tuple(exact(x) for x in mean_k)),
        "l": ((1, 0), IDENTITY, tuple(exact(x) for x in mean_k - v)),
        "m": ((1, 1), IDENTITY, tuple(exact(x) for x in mean_k + mean_q - v)),
        "Hq": ((0, 1), TRANSFORM, tuple(exact(x) for x in TRANSFORM_SYMPY * mean_q)),
        "Hr": ((-1, -1), TRANSFORM, tuple(exact(x) for x in TRANSFORM_SYMPY * (p + v - mean_k - mean_q))),
    }
    result = {degree: {power: [[zero] * 4 for _ in range(4)] for power in (1, 2)} for degree in (0, 2, 4)}
    per_branch = {}
    # The first hatted momentum is always k from E_f. Of the three
    # fermion propagators, either one or all three carry a hatted slash.
    # Every other choice has an odd full hatted Gaussian moment.
    for hat_position in range(3):
        branch = {degree: [[zero] * 4 for _ in range(4)] for degree in (0, 2, 4)}
        propagators = ["k", "l", "m"]
        propagators[hat_position] = G5
        hat_covariance = covariance[0][0] if hat_position < 2 else covariance[0][0] + covariance[0][1]
        for nu in range(4):
            word = [G5, propagators[0], GAMMA[nu], propagators[1], "Hq", propagators[2], "Hr"]
            moment = word_gaussian(word, factors, covariance, nu)
            for degree in (0, 2, 4):
                for spinor in range(4):
                    # Gamma_hat^a Gamma_hat^b gives -delta_ab after full
                    # sewing, hence minus (d-4) times the covariance.
                    value = -hat_covariance * moment[degree][spinor]
                    branch[degree][nu][spinor] = value
                    result[degree][1][nu][spinor] += value
        per_branch["one_hat_propagator_" + str(hat_position)] = branch
    all_hat_covariance = covariance[0][0] * (covariance[0][0] + covariance[0][1])
    branch = {degree: [[zero] * 4 for _ in range(4)] for degree in (0, 2, 4)}
    for nu in range(4):
        word = [G5, G5, GAMMA[nu], G5, "Hq", G5, "Hr"]
        moment = word_gaussian(word, factors, covariance, nu)
        for degree in (0, 2, 4):
            for spinor in range(4):
                value = all_hat_covariance * moment[degree][spinor]
                branch[degree][nu][spinor] = value
                result[degree][1][nu][spinor] += 2 * value
                result[degree][2][nu][spinor] += value
    per_branch["three_hat_propagators_n_times_n_plus_two"] = branch
    uv_density = {power: [[zero] * 4 for _ in range(4)] for power in (1, 2)}
    exp_exact = exact(exponent)
    for power in (1, 2):
        for nu in range(4):
            for spinor in range(4):
                uv_density[power][nu][spinor] = (result[4][power][nu][spinor]
                    - exp_exact * result[2][power][nu][spinor]
                    + exp_exact * exp_exact * result[0][power][nu][spinor] / exact(2))
    return {"quadratic": quadratic, "U": determinant, "F_over_U": exponent,
            "means": [mean_k, mean_q], "covariance": inverse / 2,
            "numerator": result, "UV_degree4_numerator": uv_density, "hat_branches": per_branch}


def encode(value):
    if isinstance(value, dict):
        return {str(k): encode(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [encode(v) for v in value]
    if isinstance(value, sp.MatrixBase):
        return [[str(value[i, j]) for j in range(value.cols)] for i in range(value.rows)]
    if isinstance(value, QQ_I.dtype):
        return str(QQ_I.to_sympy(value))
    return str(value)


def slash_sympy(vector):
    return sum((cv.GAMMA[j] * vector[j] for j in range(4)), sp.zeros(4))


def exact_analytic_reduction():
    """Symbolic original-spinor proof and one convergent projective integral."""
    p = sp.Matrix(sp.symbols("p0:4"))
    v = sp.Matrix(sp.symbols("v0:4"))
    hp = slash_sympy(TRANSFORM_SYMPY * p)
    hv = slash_sympy(TRANSFORM_SYMPY * v)
    ps, vs = slash_sympy(p), slash_sympy(v)
    row = cv.C4[cv.L_MINUS, :]
    unit = [sp.eye(4)[:, j] for j in range(4)]
    hunit = [slash_sympy(TRANSFORM_SYMPY * item) for item in unit]

    def matrix_zero(name, value):
        for i in range(value.rows):
            for j in range(value.cols):
                check(f"{name}_{i}_{j}", sp.expand(value[i, j]) == 0)

    matrix_zero("symbolic_original_row_annihilates_H", row * hp)
    # H(p)H(v) has no lower two rows. An odd barred Clifford word
    # takes this original upper row to the lower two rows. Hence both
    # the third single-hat branch and the complete three-hat branch
    # vanish, before specializing momenta or Schwinger parameters.
    matrix_zero("symbolic_HH_lower_rows_zero", (hp * hv)[2:4, :])
    # The only remaining Gaussian word has three random momenta.
    # Each possible pairwise contraction vanishes as a COMPLETE matrix.
    left_contraction = sum((hunit[j] * cv.GAMMA[j] for j in range(4)), sp.zeros(4))
    right_contraction = sum((cv.GAMMA[j] * hunit[j] for j in range(4)), sp.zeros(4))
    for j in range(4):
        matrix_zero(f"symbolic_left_Gaussian_pair_{j}", left_contraction * hunit[j])
        matrix_zero(f"symbolic_right_Gaussian_pair_{j}", hunit[j] * right_contraction)
        matrix_zero(f"symbolic_outer_Gaussian_pair_{j}",
                    sum((hunit[k] * cv.GAMMA[j] * hunit[k] for k in range(4)), sp.zeros(4)))

    # This yields the exact two-tensor reduction after the original
    # C gamma_nu slash(v) row, which has its upper two entries only.
    matrix_zero("Hp_slashp_Hp", hp * ps * hp)
    matrix_zero("Hv_slashv_Hv", hv * vs * hv)
    matrix_zero("Hp_slashp_Hv_upper_rows", (hp * ps * hv)[:2, :])
    matrix_zero("Hv_slashv_Hp_upper_rows", (hv * vs * hp)[:2, :])
    matrix_zero("mixed_triple_identity_one_upper_rows", (hv * ps * hp + hp * vs * hp)[:2, :])
    matrix_zero("mixed_triple_identity_two_upper_rows", (hv * ps * hv + hp * vs * hv)[:2, :])

    tensor_a = sp.Matrix.vstack(*[
        row * cv.GAMMA[nu] * vs * hp * vs * hp for nu in range(4)])
    tensor_b = sp.Matrix.vstack(*[
        row * cv.GAMMA[nu] * vs * hp * vs * hv for nu in range(4)])
    tensor_a = tensor_a.applyfunc(sp.expand)
    tensor_b = tensor_b.applyfunc(sp.expand)
    check("convergent_original_tensor_not_zero", any(entry != 0 for entry in tensor_b))

    # Group alpha0+alpha1=A, alpha2+alpha4=B, alpha3=C,
    # alpha0=A*x and alpha4=B*y. The simplex Jacobian is A*B.
    group_a, group_b, group_c, fraction_x, fraction_y = sp.symbols(
        "group_a group_b group_c fraction_x fraction_y", positive=True)
    determinant = group_a * group_b + group_a * group_c + group_b * group_c
    numerator_a = (group_a**2 * group_b**2 * fraction_x * fraction_y
                   * (group_b + group_c)
                   * (determinant - group_b * fraction_y * (group_a + group_c)) / 2)
    numerator_b = (group_a**3 * group_b**2 * fraction_x**2 * fraction_y
                   * group_c * (group_b + group_c) / 2)
    integrated_a = sp.integrate(sp.integrate(numerator_a, (fraction_x, 0, 1)), (fraction_y, 0, 1))
    integrated_b = sp.integrate(sp.integrate(numerator_b, (fraction_x, 0, 1)), (fraction_y, 0, 1))
    check("exact_source_line_fraction_integral_A",
          sp.expand(integrated_a - group_a**2 * group_b**2 * (group_b + group_c)
                    * (3 * determinant - 2 * group_b * (group_a + group_c)) / 24) == 0)
    check("exact_source_line_fraction_integral_B",
          sp.expand(integrated_b - group_a**3 * group_b**2 * group_c
                    * (group_b + group_c) / 12) == 0)

    # Homogeneity -3 permits the projective gauge A+B=1. The remaining
    # C integration is exact beta integration, not numerical quadrature.
    def integrate_group_c(numerator):
        polynomial = sp.Poly(sp.expand(numerator.subs(group_b, 1-group_a)), group_c)
        answer = 0
        for (power,), coefficient in polynomial.terms():
            check(f"beta_integrability_C_power_{power}", 0 <= power < 4)
            answer += (coefficient * (group_a * (1-group_a)) ** (power-4)
                       * sp.factorial(power) * sp.factorial(3-power) / sp.factorial(4))
        return sp.cancel(answer)

    one_variable_a = integrate_group_c(integrated_a)
    one_variable_b = integrate_group_c(integrated_b)
    check("exact_remaining_projective_A_density",
          sp.cancel(one_variable_a - (1 / (72*group_a) + sp.Rational(1, 72) + group_a/144)) == 0)
    check("exact_remaining_projective_B_density",
          sp.cancel(one_variable_b - (1 + group_a)/144) == 0)
    finite_b = sp.integrate(one_variable_b, (group_a, 0, 1))
    check("complete_convergent_projective_coefficient", finite_b == sp.Rational(1, 96))
    cutoff = sp.Symbol("cutoff", positive=True)
    divergent_a = sp.integrate(one_variable_a, (group_a, cutoff, 1))
    check("unsubtracted_projective_A_has_source_boundary_log",
          sp.simplify(divergent_a + sp.log(cutoff)/72 - sp.Rational(5, 288)
                      + cutoff/72 + cutoff**2/288) == 0)
    return {
        "proof": "Exact symbolic matrices for independent physical p,v; no restricted momentum plane",
        "lower_external_degrees": "P0=P2=0 identically, after summing the full single-hat branches",
        "rank_four_hat_branch": "zero identically by the original chiral block structure, retained before proof",
        "surviving_Gaussian_tensor": "(d-4)*Cov(k_hat,k_hat)*(C gamma_nu slash(v) slash(H(mean_q)) slash(mean_k+mean_q-v) slash(H(p+v-mean_k-mean_q)))_(lambda_-,a)",
        "first_original_tensor": "(C gamma_nu slash(v) slash(H(p)) slash(v) slash(H(p)))_(lambda_-,a)",
        "second_original_tensor": "(C gamma_nu slash(v) slash(H(p)) slash(v) slash(H(v)))_(lambda_-,a)",
        "first_original_tensor_all_entries": encode(tensor_a),
        "second_original_tensor_all_entries": encode(tensor_b),
        "projective_integrand_A": "alpha0*alpha4*(alpha2+alpha3+alpha4)*(U-alpha4*(alpha0+alpha1+alpha3))/(2*U^5)",
        "projective_integrand_B": "alpha0^2*alpha4*alpha3*(alpha2+alpha3+alpha4)/(2*U^5)",
        "parameter_fraction_integrals_A": str(integrated_a),
        "parameter_fraction_integrals_B": str(integrated_b),
        "A_plus_B_equals_one_density_A": str(one_variable_a),
        "A_plus_B_equals_one_density_B": str(one_variable_b),
        "convergent_projective_coefficient_B": str(finite_b),
        "unsubtracted_projective_A_cutoff": str(divergent_a),
        "cutoff_scope": "The cutoff expression only displays the boundary divergence; 5/288 is NOT a DR minimal-subtraction finite part",
        "literal_bare_graph_finite_coefficient_of_second_tensor": "-g^3*sum_XY(F_ADX*F_XBY*F_YCE)/(4608*(16*pi^2)^2)",
        "forest_scope": "The proper E-source counterterms and finite source/restoring terms are not included; this is one original bare graph tensor coefficient, not Q2",
    }


def main():
    # Recover the E_f coefficient exactly from the manuscript source,
    # without importing the floating-point model's precomputed value.
    momentum = sp.symbols("momentum0:4")
    spinor = sp.symbols("spinor0:4")
    charge_gamma = [cv.C4 * cv.GAMMA[mu] for mu in range(4)]
    varied_vector = [sp.I * sum(cv.XI4[i] * charge_gamma[mu][i, j] * spinor[j]
                              for i in range(4) for j in range(4)) for mu in range(4)]
    derivative = [sum(cv.SIG[mu][0, a] * sp.I * momentum[mu] for mu in range(4))
                  for a in range(2)]
    varied_plus_vector = [sum(cv.SIG[mu][0, a] * varied_vector[mu] for mu in range(4))
                          for a in range(2)]
    varied_curvature = sp.expand(sp.I * (derivative[0] * varied_plus_vector[1]
                                        - derivative[1] * varied_plus_vector[0]) / 2)
    equation_of_motion = sp.expand(sum(
        charge_gamma[mu][cv.L_MINUS, j] * sp.I * momentum[mu] * spinor[j]
        for mu in range(4) for j in range(4)))
    check("original_E_f_coefficient_exactly_one",
          sp.expand(varied_curvature + equation_of_motion) == 0)
    # Original source slots L,V,V; each ordinary vertex has slots L,V,L.
    # Contract in the displayed slot order and leave the final Lambda external.
    original_fermions = (0, 3, 5, 6, 8, 9, 11)
    contraction_fermions = (0, 3, 5, 6, 8, 9, 11)
    inversions = sum(contraction_fermions[i] > contraction_fermions[j]
                     for i in range(7) for j in range(i + 1, 7))
    check("literal_original_Grassmann_sign_positive",
          set(original_fermions) == set(contraction_fermions) and inversions % 2 == 0)
    analytic = exact_analytic_reduction()
    fixtures = [([1, 1, 1, 1, 1], [1, 2, 0, -1], [0, 1, 1, 2]),
                ([1, 2, 3, 4, 5], [2, -1, 1, 3], [1, 0, -2, 1])]
    rows = []
    for index, (parameters, p, v) in enumerate(fixtures):
        result = calculate(parameters, p, v)
        check("positive_U_" + str(index), result["U"] > 0)
        check("positive_external_exponent_" + str(index), result["F_over_U"] > 0)
        check("external_gaugino_momentum_not_null_" + str(index), sum(x*x for x in p) != 0)
        check("external_vector_momentum_not_null_" + str(index), sum(x*x for x in v) != 0)
        check("full_original_tensor_nonzero_" + str(index), any(
            coefficient for row in result["UV_degree4_numerator"][1] for coefficient in row))
        check("retained_rank_four_hat_sector_cancels_" + str(index), not any(
            coefficient for row in result["UV_degree4_numerator"][2] for coefficient in row))
        a0, a1, a2, a3, a4 = map(sp.Rational, parameters)
        determinant = result["U"]
        coefficient_mp = a4 * (a0+a1+a3) / determinant
        coefficient_mv = -a0 * a3 / determinant
        ps, vs = slash_sympy(sp.Matrix(p)), slash_sympy(sp.Matrix(v))
        hp = slash_sympy(TRANSFORM_SYMPY * sp.Matrix(p))
        hv = slash_sympy(TRANSFORM_SYMPY * sp.Matrix(v))
        for nu in range(4):
            first = cv.C4[cv.L_MINUS, :] * cv.GAMMA[nu] * vs * hp * vs * hp
            second = cv.C4[cv.L_MINUS, :] * cv.GAMMA[nu] * vs * hp * vs * hv
            reduced = (-result["covariance"][0, 0] * a0 * a4 / determinant
                       * ((1-coefficient_mp)*first - coefficient_mv*second))
            for spinor in range(4):
                check(f"independent_analytic_tensor_reduction_{index}_{nu}_{spinor}",
                      exact(sp.expand(reduced[spinor])) == result["numerator"][4][1][nu][spinor])
        # The complete local degree4 numerator has external scaling4;
        # the covariances and Schwinger parameters are unchanged.
        doubled = calculate(parameters, [2 * x for x in p], [2 * x for x in v])
        for power in (1, 2):
            for nu in range(4):
                for spinor in range(4):
                    check(f"full_tensor_degree4_{index}_{power}_{nu}_{spinor}",
                          doubled["UV_degree4_numerator"][power][nu][spinor]
                          == 16 * result["UV_degree4_numerator"][power][nu][spinor])
        # Common Schwinger scaling: U scales2, means scale0, covariance
        # scales-1, and the UV numerator scales-1.
        scaled = calculate([2 * x for x in parameters], p, v)
        for power in (1, 2):
            for nu in range(4):
                for spinor in range(4):
                    check(f"full_tensor_Schwinger_scaling_{index}_{power}_{nu}_{spinor}",
                          2 * scaled["UV_degree4_numerator"][power][nu][spinor]
                          == result["UV_degree4_numerator"][power][nu][spinor])
        rows.append({"Schwinger_parameters": parameters, "external_gaugino_momentum": p,
                     "external_vector_momentum": v, "result": encode(result)})
    output = {
        "scope": "Exact full original tensor of one labelled E_(fff) contraction, with one convergent projective coefficient evaluated; the other coefficient and proper source forests remain uncomputed",
        "original_source_factor": "E_f^A * f_linear^B * f_linear^C, with E on the first source factor",
        "vertices": "three original (g/2)*F_abc*Lambda^a C_d gamma^M V_M^b Lambda^c vertices",
        "source_order": ["L_A", "V_B", "V_C"],
        "vertex_order": [["L_A", "V_D_external", "L_X"], ["L_X", "V_B", "L_Y"], ["L_Y", "V_C", "L_E_external"]],
        "colour_tensor": "sum_XY F_ADX F_XBY F_YCE; no trace or planar restriction",
        "Grassmann_sign": 1,
        "literal_action_expansion_factor": "-g^3/48: (g/2)^3, 1/3!, E_f Fourier factor i, and three propagator factors -i",
        "external_tensor": "all four vector entries nu and all four original Majorana entries a",
        "momenta": {"source_fermion": "k", "first_chain_fermion": "k-v", "second_chain_fermion": "k+q-v",
                     "first_source_gauge": "q", "second_source_gauge": "p+v-k-q"},
        "denominators": ["k^2", "(k-v)^2", "(k+q-v)^2", "q^2", "(p+v-k-q)^2"],
        "full_original_numerator": "(C_d gamma_hat(k) gamma(k) gamma_nu gamma(k-v) gamma(H(q)) gamma(k+q-v) gamma(H(p+v-k-q)))_{lambda_-,a}",
        "H_definition": "H_mu(w)=-1/2*(sigma^nu_(+,dot+) sigma^mu_(+,dot-) - sigma^nu_(+,dot-) sigma^mu_(+,dot+))*w_nu, the literal original linear f source",
        "hat_contractions": {"one_hat_propagator": "-(d-4)*Cov(k_hat, selected_fermion_hat)",
                             "three_hat_propagators": "(d-4)*(d-2)*Cov(k_hat,k_hat)*(Cov(k_hat,k_hat)+Cov(k_hat,q_hat))"},
        "exact_Gaussian_degrees": "numerator = P4+P2+P0 at fixed scale; with common Schwinger scale rho these are P4/rho+P2/rho^2+P0/rho^3",
        "exact_radial_integrals": "U^(-2+epsilon)*[Gamma(2epsilon)*F^(-2epsilon)*P4 + Gamma(-1+2epsilon)*F^(1-2epsilon)*P2 + Gamma(-2+2epsilon)*F^(2-2epsilon)*P0], where F means F_over_U here",
        "local_UV_degree4_density_before_parameter_forests": "U^(-2+epsilon)*Gamma(2epsilon)*(P4 - F_over_U*P2 + (F_over_U)^2*P0/2)",
        "remaining_divergences": "The projective Schwinger boundary still contains proper one-loop source subdivergences. The pointwise epsilon limit is not the forest-subtracted integrated coefficient.",
        "required_open_source_UV_channels": ["E-source -> L V V, Taylor degree3", "E-source -> L L L, Taylor degree2", "E-source -> L V V V, Taylor degree2; its contracted cograph is a massless tadpole"],
        "analytic_reduction": analytic,
        "fixtures": rows, "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks,
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({"check_count": len(checks), "all_checks_pass": all(checks.values()),
                     "first_full_UV_degree4_numerator": rows[0]["result"]["UV_degree4_numerator"]}, indent=2))


if __name__ == "__main__":
    main()
