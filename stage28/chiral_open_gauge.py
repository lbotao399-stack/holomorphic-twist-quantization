#!/usr/bin/env python3
"""Open d-dimensional pure-SYM gauge and ghost one-loop counterterms.

All gauge, ghost and Majorana numerators are contracted before evaluating
the scalar bubble. The generic-d result retains every external Lorentz
component and hatted momentum. Original exact Wick rules separately check
the physical entries and the auxiliary-mass counterterm.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path
import sys

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage25"))
import conventions as CV
from chiral_open_selfenergy import hats, matrix_record


def gauge_numerator(d):
    # Original symmetrized cubic vertex:
    # i*g*F_CAB [delta_MA*(p-k)_B + delta_AB*(p+2k)_M
    #           +delta_BM*(-2p-k)_A].  Contract its nine terms with
    # the second vertex, keeping M,N free and A,B summed.
    def terms(external):
        return [((external, "A"), "B", (1, -1)),
                (("A", "B"), external, (1, 2)),
                (("B", external), "A", (-2, -1))]
    result = {key: sp.Integer(0) for key in
              ("p2_delta", "pk_delta", "k2_delta", "pp", "pk", "kp", "kk")}
    rows = []
    for first, second in itertools.product(terms("M"), terms("N")):
        parents = {x: x for x in ("M", "N", "A", "B")}
        def find(x):
            while parents[x] != x:
                x = parents[x]
            return x
        for a, b in (first[0], second[0]):
            parents[find(a)] = find(b)
        left, right = find(first[1]), find(second[1])
        m, n = find("M"), find("N")
        used = {m, n, left, right}
        closed = len({find(x) for x in parents} - used)
        factor = d ** closed
        local = {key: sp.Integer(0) for key in result}
        if m == n:
            assert left == right and left != m
            for a, b in itertools.product(range(2), repeat=2):
                key = "p2_delta" if a == b == 0 else ("k2_delta" if a == b == 1 else "pk_delta")
                local[key] += factor * first[2][a] * second[2][b]
        else:
            assert {left, right} == {m, n}
            for a, b in itertools.product(range(2), repeat=2):
                aa, bb = (a, b) if left == m else (b, a)
                key = ("p" if aa == 0 else "k") + ("p" if bb == 0 else "k")
                local[key] += factor * first[2][a] * second[2][b]
        for key, value in local.items():
            result[key] += value
        rows.append({key: str(sp.expand(value)) for key, value in local.items()})
    result = {key: sp.expand(value) for key, value in result.items()}
    assert result == {"p2_delta": 5, "pk_delta": 2, "k2_delta": 2,
                      "pp": d - 6, "pk": 2 * d - 3, "kp": 2 * d - 3,
                      "kk": 4 * d - 6}
    return result, rows


def integrate_rank_two(numerator, d):
    # Ratios to the exact massless scalar bubble. The trace of the k_M k_N
    # integral is zero because the remaining one-propagator integral is
    # massless and scaleless; no external field is on shell.
    half = sp.Rational(1, 2)
    delta = (sp.sympify(numerator.get("p2_delta", 0)) - half * numerator.get("pk_delta", 0)
             - numerator.get("kk", 0) / (4 * (d - 1)))
    pp = (sp.sympify(numerator.get("pp", 0)) - half * numerator.get("pk", 0)
          - half * numerator.get("kp", 0)
          + numerator.get("kk", 0) * d / (4 * (d - 1)))
    return sp.factor(delta), sp.factor(pp)


def four_gluon_exact(E):
    B = E.B
    q = -sp.Rational(1, 4)
    slots = lambda: [B.Slot("V", x) for x in ("b", "c", "d", "e")]
    colour = [("_x", "b", "c"), ("_x", "d", "e")]
    tensor = np.empty((4, 4, 4, 4), dtype=object)
    for a, b, c, e in itertools.product(range(4), repeat=4):
        tensor[a, b, c, e] = q * int(a == c) * int(b == e)
    terms = [E.EX.term(slots(), tensor, colour=colour, name="exact_four_gluon_bbbb")]
    for pair, label in (((0, 2), "m"), ((1, 3), "n")):
        fields = slots()
        for index in pair:
            fields[index] = B.Slot("V", fields[index].col, True, label)
        terms.append(E.EX.term(fields, q * sp.eye(4), colour=colour,
                               name="exact_four_gluon_hat_pair_" + label))
    fields = [B.Slot("V", "b", True, "m"), B.Slot("V", "c", True, "n"),
              B.Slot("V", "d", True, "m"), B.Slot("V", "e", True, "n")]
    terms.append(E.EX.term(fields, q, colour=colour, name="exact_four_gluon_hhhh"))
    return B.Vertex("exact_four_gluon", terms, 2)


def original_wick_checks(poles):
    import exact_fp_engine as E
    from derivative_taylor_replay import TaylorEngine

    vertices = {"gauge": E.FV.three_gluon(), "ghost": E.ghost_gluon(),
                "Majorana": E.EX.exact_vertices()[0]}
    colour = ((("C", "x0", "x1"), ("D", "x0", "x1")), ())
    p = sp.symbols("p0:4")
    p2 = sum(x ** 2 for x in p)
    expected = {name: sp.Matrix(4, 4, lambda a, b:
                    sp.expand(delta * p2 * int(a == b) + longitudinal * p[a] * p[b]))
                for name, (delta, longitudinal) in poles.items()}
    rows = []
    for name, vertex in vertices.items():
        engine = TaylorEngine(1, 2)
        ring = E.EX.ExactRing(E.EX.Model, engine)
        values = ring.run(vertex, [vertex], [("V", [1], "C"), ("V", [-1], "D")])
        assert set(values) == {colour}, (name, set(values))
        actual = sp.zeros(4)
        for powers, dimensions in values[colour].items():
            tensor = dimensions.get(0)
            if tensor is None:
                continue
            monomial = sp.prod(p[i] ** powers[i] for i in range(4))
            for a, b in itertools.product(range(4), repeat=2):
                actual[a, b] += E.expression(tensor[a, b]) * monomial / 2
        actual = actual.applyfunc(sp.expand)
        assert actual == expected[name], (name, actual, expected[name])
        rows.append({"loop": name, "complete_physical_pole": matrix_record(actual),
                     "polynomial_entries_checked_including_zero": 160})

    ghost = vertices["ghost"]
    ring = E.EX.ExactRing(E.EX.Model, TaylorEngine(1, 2))
    values = ring.run(ghost, [ghost], [("cb", [1], "C"), ("c", [-1], "D")])
    assert set(values) == {colour}
    ghost_actual = sp.expand(sum(
        E.expression(dimensions[0][()]) * sp.prod(p[i] ** powers[i] for i in range(4)) / 2
        for powers, dimensions in values[colour].items() if 0 in dimensions))
    assert ghost_actual == p2 / 2

    class MassivePoleEngine(TaylorEngine):
        def uv(self, polynomial, hat_count):
            output = {}
            for (power, ke, ee), tensor in polynomial.t.items():
                if any(a % 2 for a in ke):
                    continue
                degree = sum(ke) + hat_count
                if degree % 2:
                    continue
                rank = degree // 2
                mass_power = rank + 2 - power
                if mass_power < 0:
                    continue
                assert mass_power == 1, (power, degree, ee)
                pairings = math.prod(E.B.dfact(a - 1) for a in ke)
                factor = sp.Rational((-1) ** mass_power * pairings,
                                     2 ** rank * math.factorial(power - 1) * math.factorial(mass_power))
                value = tensor * factor
                output[ee] = output[ee] + value if ee in output else value
            return output

    mass_expected = {"gauge": -sp.Rational(9, 2), "ghost": sp.Rational(1, 2),
                     "Majorana": -2, "quartic": 3}
    mass_rows = []
    for name, vertex in dict(vertices, quartic=four_gluon_exact(E)).items():
        ring = E.EX.ExactRing(E.EX.Model, MassivePoleEngine(1, 0))
        sequence = [] if name == "quartic" else [vertex]
        divisor = 1 if name == "quartic" else 2
        values = ring.run(vertex, sequence, [("V", [1], "C"), ("V", [-1], "D")])
        assert set(values) == {colour}, (name, set(values))
        actual = sp.zeros(4)
        for powers, dimensions in values[colour].items():
            assert sum(powers) == 0
            tensor = dimensions.get(0)
            if tensor is not None:
                for a, b in itertools.product(range(4), repeat=2):
                    actual[a, b] += E.expression(tensor[a, b]) / divisor
        assert actual == mass_expected[name] * sp.eye(4), (name, actual)
        mass_rows.append({"loop": name, "complete_physical_auxiliary_mass_pole": matrix_record(actual),
                          "entries_checked": 16})
    return {"colour": colour, "vector_poles": rows,
            "ghost_external_order": "barc^C(p), c^D(-p)",
            "complete_ghost_pole": str(ghost_actual),
            "ghost_polynomial_entries_checked_including_zero": 10,
            "auxiliary_mass_poles": mass_rows,
            "auxiliary_mass_total": str(sum(mass_expected.values())),
            "original_action_and_Wick_normalization_match": True}


def open_trace_checks():
    rows = []
    for count in (1, 3):
        hat = hats(count)
        one = sp.eye(hat[0].rows)
        gamma = [sp.kronecker_product(g, one) for g in CV.GAMMA]
        gamma += [sp.kronecker_product(CV.G5, g) for g in hat]
        size = len(gamma)
        pairs = {(a, b): gamma[a] * gamma[b] for a, b in itertools.product(range(size), repeat=2)}
        complete = []
        for m, r, n, t in itertools.product(range(size), repeat=4):
            # Closed original Majorana loop: tr_hat(1)=1, tr_spinor(1)=4.
            actual = sp.trace(pairs[m, r] * pairs[n, t]) / one.rows
            expected = 4 * (int(m == r) * int(n == t) - int(m == n) * int(r == t)
                            + int(m == t) * int(r == n))
            assert actual == expected
            if actual:
                complete.append({"indices": [m, r, n, t], "coefficient": str(actual)})
        rows.append({"hat_dimension": count, "open_Lorentz_shape": [size] * 4,
                     "normalised_closed_spinor_trace_of_identity": 4,
                     "entries_checked": size ** 4, "unlisted_entries": "0", "entries": complete})
    return rows


def cubic_vertex_checks():
    rows = []
    for dimension in (5, 7):
        p = sp.symbols("p0:" + str(dimension))
        k = sp.symbols("k0:" + str(dimension))
        momenta = (p, k, tuple(-a - b for a, b in zip(p, k)))
        checks = 0
        for m, a, b in itertools.product(range(dimension), repeat=3):
            indices = (m, a, b)
            literal = 0
            for permutation in itertools.permutations(range(3)):
                sign = (-1) ** sum(permutation[i] > permutation[j]
                                   for i in range(3) for j in range(i + 1, 3))
                # Divide the literal -i vertex by i, with all six original
                # slot assignments and the antisymmetric colour tensor.
                literal -= sign * int(indices[permutation[0]] == indices[permutation[2]]) * momenta[permutation[0]][indices[permutation[1]]]
            expected = (int(m == a) * (p[b] - k[b])
                        + int(a == b) * (p[m] + 2 * k[m])
                        + int(b == m) * (-2 * p[a] - k[a]))
            assert sp.expand(literal - expected) == 0
            checks += 1
        rows.append({"dimension": dimension, "full_original_cubic_vertex_entries_checked": checks,
                     "hat_external_momentum_and_vector_components_retained": True})
    return rows


def certificate():
    d = sp.Symbol("d")
    gauge, nine_terms = gauge_numerator(d)
    ghost = {"kk": -sp.Integer(1), "kp": -sp.Integer(1)}
    # The minus half is the Majorana closed-loop factor. The four-gamma
    # trace is expanded with its three exact Clifford pairings.
    majorana = {"kk": -sp.Integer(4), "pk": -sp.Integer(2), "kp": -sp.Integer(2),
                "k2_delta": sp.Integer(2), "pk_delta": sp.Integer(2)}
    integrated = {"gauge": tuple(sp.factor(x / 2) for x in integrate_rank_two(gauge, d)),
                  "ghost": integrate_rank_two(ghost, d),
                  "Majorana": integrate_rank_two(majorana, d)}
    total = tuple(sp.factor(sum(value[i] for value in integrated.values())) for i in range(2))
    assert all(sp.cancel(a - b) == 0 for a, b in zip(total,
               ((d + 2) / (2 * (d - 1)), -(d + 2) / (2 * (d - 1)))))
    assert sp.cancel(integrated["gauge"][0] + integrated["ghost"][0] - (3 * d - 2) / (2 * (d - 1))) == 0
    assert all(sp.factor(value[0] + value[1]) == 0 for value in
               (total, integrated["Majorana"], tuple(integrated["gauge"][i] + integrated["ghost"][i] for i in range(2))))
    poles = {name: tuple(value.subs(d, 4) for value in row) for name, row in integrated.items()}
    assert poles == {"gauge": (sp.Rational(19, 12), -sp.Rational(11, 6)),
                     "ghost": (sp.Rational(1, 12), sp.Rational(1, 6)),
                     "Majorana": (-sp.Rational(2, 3), sp.Rational(2, 3))}

    # Exact scalar tensor ratios from beta integrals, before d is set to4.
    a = sp.Symbol("a", positive=True)
    beta_ratio = sp.gamma(a + 1) ** 2 * sp.gamma(2 * a) / (sp.gamma(2 * a + 2) * sp.gamma(a) ** 2)
    x2_ratio = sp.gamma(a + 2) * sp.gamma(2 * a) / (sp.gamma(2 * a + 2) * sp.gamma(a))
    beta_ratio = sp.simplify(sp.expand_func(beta_ratio)).subs(a, d / 2 - 1)
    x2_ratio = sp.simplify(sp.expand_func(x2_ratio)).subs(a, d / 2 - 1)
    assert sp.cancel(-beta_ratio / (d - 2) + 1 / (4 * (d - 1))) == 0
    assert sp.cancel(x2_ratio - d / (4 * (d - 1))) == 0

    # All-propagator common-mass infrared rearrangement, p=0. Fermion
    # numerators remain slash k. This auxiliary counterterm is additional
    # to the physical massless two-point counterterm.
    mass = {"gauge": sp.factor((gauge["k2_delta"] + gauge["kk"] / d) / 2 * d / 2),
            "quartic": -sp.Rational(1, 2) * (d + d - 1 - 1),
            "ghost": sp.factor(ghost["kk"] / d * d / 2),
            "Majorana": sp.factor((majorana["k2_delta"] + majorana["kk"] / d) * d / 2)}
    assert sp.expand(sum(mass.values()) - 3 * (d - 2) / 2) == 0
    mass_a, mass_b, k_squared = sp.symbols("mass_a_squared mass_b_squared k_squared")
    partial_fractions = (mass_a / (mass_a - mass_b) / (k_squared + mass_a)
                         - mass_b / (mass_a - mass_b) / (k_squared + mass_b))
    assert sp.cancel(partial_fractions - k_squared / ((k_squared + mass_a) * (k_squared + mass_b))) == 0
    unequal_mass_pole = sp.cancel((-mass_a ** 2 + mass_b ** 2) / (mass_a - mass_b))
    assert sp.expand(unequal_mass_pole + mass_a + mass_b) == 0
    return {"schema": "stage28-open-gauge-counterterms-v1",
            "theory": "pure N=1 SYM, original BMHV continuation, Feynman gauge, exp(S/hbar)",
            "external_vector_order": "V_M^C(p), V_N^D(-p), full d-dimensional M,N,p",
            "colour": "F_Cxy*F_Dxy",
            "gauge_numerator_basis": "p2_delta=p^2*delta_MN, pk_delta=(p.k)*delta_MN, k2_delta=k^2*delta_MN, pp=p_M*p_N, pk=p_M*k_N, kp=k_M*p_N, kk=k_M*k_N",
            "nine_original_cubic_vertex_contractions": nine_terms,
            "literal_cubic_vertex_replays": cubic_vertex_checks(),
            "complete_gauge_numerator": {key: str(value) for key, value in gauge.items()},
            "complete_ghost_numerator_including_sign": {key: str(value) for key, value in ghost.items()},
            "complete_Majorana_numerator_including_sign_and_half": {key: str(value) for key, value in majorana.items()},
            "diagram_factors": {"gauge": "+1/2", "ghost": "-1", "Majorana_closed_trace": "-1/2", "massless_quartic_tadpole": "0 (scaleless)"},
            "scalar_bubble": "mu^(2*epsilon)/(4*pi)^(2-epsilon)*Gamma(epsilon)*Gamma(1-epsilon)^2/Gamma(2-2*epsilon)*(bar_p^2+hat_p^2)^(-epsilon)",
            "exact_tensor_integral_ratios_to_bubble": {"integral_k_M": "-p_M/2", "integral_k_M_k_N": "(d*p_M*p_N-p^2*delta_MN)/(4*(d-1))", "integral_k_squared": "0"},
            "full_generic_d_coefficients_of_p2_delta_and_pp": {key: [str(value) for value in row] for key, row in integrated.items()},
            "full_generic_d_total": [str(value) for value in total],
            "pole_coefficients_by_loop": {key: [str(value) for value in row] for key, row in poles.items()},
            "complete_vector_loop_pole": "+g^2/(16*pi^2*epsilon)*F_Cxy*F_Dxy*(p^2*delta_MN-p_M*p_N)",
            "complete_vector_MS_counterterm": "-g^2/(16*pi^2*epsilon)*F_Cxy*F_Dxy*(p^2*delta_MN-p_M*p_N)",
            "complete_vector_open_blocks": {"bar_bar": "(bar_p^2+hat_p^2)*delta_mu_nu-bar_p_mu*bar_p_nu", "bar_hat": "-bar_p_mu*hat_p_n", "hat_bar": "-hat_p_m*bar_p_nu", "hat_hat": "(bar_p^2+hat_p^2)*hat_delta_mn-hat_p_m*hat_p_n"},
            "ghost_two_point": {"external_order": "barc^C(p), c^D(-p)", "full_bare_loop": "+g^2/2*F_Cxy*F_Dxy*(bar_p^2+hat_p^2)*scalar_bubble", "MS_counterterm": "-g^2/(32*pi^2*epsilon)*F_Cxy*F_Dxy*(bar_p^2+hat_p^2)"},
            "common_mass_rearrangement": {"prescription": "All internal denominators k^2+m^2, original numerators unchanged, external p=0", "tadpole": "mu^(2*epsilon)/(4*pi)^(2-epsilon)*Gamma(epsilon-1)*(m^2)^(1-epsilon)", "coefficients_relative_to_g2_FF_delta_tadpole": {key: str(value) for key, value in mass.items()}, "total_relative_to_tadpole": str(sp.factor(sum(mass.values()))), "loop_mass_pole": "-3*g^2*m^2/(16*pi^2*epsilon)*F_Cxy*F_Dxy*delta_MN", "MS_mass_counterterm": "+3*g^2*m^2/(16*pi^2*epsilon)*F_Cxy*F_Dxy*delta_MN", "physical_massless_theory_counterterm": False},
            "line_dependent_auxiliary_mass_poles": {"scalar_bubble_with_k_squared_numerator": str(unequal_mass_pole), "coefficient_unit": "g^2*F_Cxy*F_Dxy*delta_MN/(16*pi^2*epsilon)", "gauge_cubic": "-9/4*(mass_a_squared+mass_b_squared)", "ghost": "+1/4*(mass_a_squared+mass_b_squared)", "Majorana": "-(mass_a_squared+mass_b_squared)", "quartic_gauge_tadpole": "+3*mass_internal_vector_squared", "qualification": "Each mass belongs to that diagram's actual denominator. A common-mass total cannot simply be used for a mixed-mass forest."},
            "complete_open_Clifford_trace_replays": open_trace_checks(),
            "original_exact_Wick_checks": original_wick_checks(poles),
            "scope": "Complete open one-loop gauge and ghost two-point counterterms and common-mass auxiliary gauge mass subtraction. No claim of a complete two-loop source forest or Q2.",
            "all_checks_pass": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    output = json.dumps(certificate(), indent=2, sort_keys=True) + "\n"
    path = Path(__file__).with_suffix(".json")
    if args.check:
        assert path.read_text() == output, "chiral_open_gauge.json differs"
    else:
        path.write_text(output)
    print("open gauge/ghost counterterms: full generic-d tensors, all loop signs, physical490 coefficient checks and64 mass-pole entries; all pass")


if __name__ == "__main__":
    main()
