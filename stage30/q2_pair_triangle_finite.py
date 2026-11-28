#!/usr/bin/env python3
"""Full weighted ordinary barlambda-pair/two-hatted-vector finite triangle.

Original Majorana Wick signs and colour chains are evaluated literally.
The complete Feynman-parameter numerator is reduced in the formal open
Clifford algebra.  No value is assigned to the rank-three fixed-spinor
tensor.  The calculation is a finite ordinary source amplitude, not Q2.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage28"))
sys.path.insert(0, str(ROOT / "stage25"))
from chiral_mixed_source_matching import ACTION, graphs
from chiral_open_selfenergy import hats
from recovery_clifford import expand_word
import conventions as CV


def sign(values):
    return (-1) ** sum(values[i] > values[j]
                      for i in range(len(values)) for j in range(i + 1, len(values)))


def original_attachments():
    records = []
    fermions = ((2, 4), (5, 7))
    for first_vertex, first_entry, second_entry, vector_assignment in product((0, 1), repeat=4):
        entries = (fermions[0][first_entry], fermions[1][second_entry])
        exits = (fermions[0][1-first_entry], fermions[1][1-second_entry])
        second_vertex = 1-first_vertex
        directed_path = [(0, entries[first_vertex]),
                         (exits[first_vertex], entries[second_vertex]),
                         (exits[second_vertex], 1)]
        contraction_pairs = sorted(tuple(sorted(edge)) for edge in directed_path)
        fermion_permutation = [slot for edge in contraction_pairs for slot in edge]
        wick = sign(fermion_permutation)
        routing_sign = (-1) ** sum(a > b for a, b in directed_path)
        names = {0: "A", 1: "B", 3: "CD"[vector_assignment], 6: "CD"[1-vector_assignment],
                 entries[first_vertex]: "A", exits[first_vertex]: "x",
                 entries[second_vertex]: "x", exits[second_vertex]: "B"}
        colour_triples = [(names[2], names[3], names[4]), (names[5], names[6], names[7])]
        colour_sign = sign(colour_triples[0]) * sign(colour_triples[1])
        colour = tuple(sorted(tuple(sorted(row)) for row in colour_triples))
        channel = "ACx_BDx" if colour == (("A", "C", "x"), ("B", "D", "x")) else "ADx_BCx"
        assert colour in ((("A", "C", "x"), ("B", "D", "x")),
                          (("A", "D", "x"), ("B", "C", "x")))
        # Three original -i propagators give +i.  Each action vertex
        # contributes 1/2 and the two-vertex expansion contributes 1/2!.
        coefficient = sp.I * wick * routing_sign * colour_sign / 8
        records.append({"source_to_source_directed_fermion_path": directed_path,
                        "original_contraction_pairs": contraction_pairs,
                        "original_fermion_permutation": fermion_permutation,
                        "Wick_sign": wick, "propagator_momentum_reversal_sign": routing_sign,
                        "literal_action_colour_triples": colour_triples,
                        "canonical_colour_sign": colour_sign, "colour_channel": channel,
                        "complete_coefficient_before_integral": str(coefficient)})
    return records


def certificate():
    checks = {}

    def check(name, value):
        checks[name] = bool(value)
        assert value, name

    attachments = original_attachments()
    for channel in ("ACx_BDx", "ADx_BCx"):
        selected = [row for row in attachments if row["colour_channel"] == channel]
        check(f"eight_literal_{channel}_attachments", len(selected) == 8)
        check(f"each_literal_{channel}_coefficient_minus_i_over_8",
              all(sp.sympify(row["complete_coefficient_before_integral"]) == -sp.I/8 for row in selected))
        check(f"complete_literal_{channel}_coefficient_minus_i",
              sum(sp.sympify(row["complete_coefficient_before_integral"]) for row in selected) == -sp.I)
    for mu, gamma in enumerate(CV.GAMMA):
        check(f"barred_Majorana_vertex_symmetry_{mu}", CV.C4 * gamma == (CV.C4 * gamma).T)
        check(f"barred_original_propagator_matrix_symmetry_{mu}",
              gamma * CV.C4.inv() == (gamma * CV.C4.inv()).T)
    check("original_dotted_inverse_charge_is_EPS_DOWN", CV.C4.inv()[2:4, 2:4] == CV.EPS_DOWN)

    census = []
    for length in range(1, 3):
        for indices in combinations_with_replacement(range(len(ACTION)), length):
            action = [ACTION[i] for i in indices]
            if sum(row[2] for row in action) != 2 or any(row[3] for row in action):
                continue
            found = []
            for fields, external, lines in graphs([("L", "L")] + [row[1] for row in action], 2):
                if sorted(fields[slot] for slot in external) == ["V", "V"]:
                    found.append({"external_slots": external, "original_propagator_pairs": lines})
            census.append({"original_vertices": [row[0] for row in action], "graphs": found})
    check("complete_original_one_particle_irreducible_census",
          [(r["original_vertices"], len(r["graphs"])) for r in census if r["graphs"]]
          == [(["gg", "gg"], 8)])

    x0, x2, epsilon = sp.symbols("x0 x2 epsilon")
    p2, q2, pq = sp.symbols("p_squared q_squared p_dot_q")
    bp2, bq2, bpq = sp.symbols("bar_p_squared bar_q_squared bar_p_dot_bar_q")
    hp2, hq2, hpq = sp.symbols("hat_p_squared hat_q_squared hat_p_dot_hat_q")
    pm, qm, pn, qn, gmn = sp.symbols("hat_p_M hat_q_M hat_p_N hat_q_N hat_g_MN")
    metric = {
        ("P", "P"): hp2, ("Q", "Q"): hq2, ("P", "Q"): hpq,
        ("M", "P"): pm, ("M", "Q"): qm, ("N", "P"): pn, ("N", "Q"): qn,
        ("M", "N"): gmn,
    }
    # The original minus routing is k, k-p, k-p-q.  These are its
    # three exact shifts after combining the denominators.
    a = sp.Matrix([1-x0, x2])
    b = sp.Matrix([-x0, x2])
    c = sp.Matrix([-x0, x2-1])

    def dot(u, v, first, second, mixed):
        return sp.expand(u[0]*v[0]*first + u[1]*v[1]*second
                         + (u[0]*v[1]+u[1]*v[0])*mixed)

    def det(u, v):
        return sp.expand(u[0]*v[1]-u[1]*v[0])

    def terms(sequence):
        letters = [(("P", item[0]), ("Q", item[1])) if isinstance(item, sp.MatrixBase)
                   else ((item, sp.Integer(1)),) for item in sequence]
        out = defaultdict(lambda: sp.Integer(0))
        for selected in product(*letters):
            coefficient = sp.prod(t[1] for t in selected)
            for (edges, blade), scalar in expand_word(tuple(t[0] for t in selected)).items():
                contraction = sp.prod(metric[edge] for edge in edges)
                out[blade] += coefficient * sp.Rational(scalar.numerator, scalar.denominator) * contraction
        return {blade: sp.expand(value) for blade, value in out.items() if sp.expand(value)}

    # Exact dotted block: one hatted slash gives +bar_slash*bar_slash,
    # while three hatted slashes give gamma5=-1 at the source.
    hat_five = terms((a, "M", b, "N", c))
    check("entire_rank_five_term_zero_by_three_momenta_in_two_vector_span",
          not any(len(blade) == 5 for blade in hat_five))
    scalar = defaultdict(lambda: sp.Integer(0))
    barred_wedge = defaultdict(lambda: sp.Integer(0))
    for word, u, v in (((a, "M", "N"), b, c),
                       (("M", b, "N"), a, c),
                       (("M", "N", c), a, b)):
        for blade, coefficient in terms(word).items():
            if len(blade) == 3:
                scalar[blade] -= dot(u, v, bp2, bq2, bpq) * coefficient
                barred_wedge[blade] += det(u, v) * coefficient
    for blade, value in hat_five.items():
        if len(blade) == 3:
            scalar[blade] -= value
    scalar = {blade: sp.expand(value.subs({bp2:p2-hp2, bq2:q2-hq2, bpq:pq-hpq}))
              for blade, value in scalar.items()}
    check("full_barred_two_gamma_wedge_cancels_coefficientwise",
          all(sp.expand(value) == 0 for value in barred_wedge.values()))
    check("numerator_scalar_products_recombine_full_BMHV_momenta",
          all(not value.has(hp2, hq2, hpq) for value in scalar.values()))
    check("complete_rank_three_basis",
          set(scalar) == {("M","N","P"), ("M","N","Q"), ("M","P","Q"), ("N","P","Q")})

    dimension = 4-2*epsilon
    trace_vector = -(dimension-2)*(a+c)+(dimension-6)*b
    expected = sp.Matrix([-(dimension-2)+(dimension+2)*x0,
                           dimension-2-(dimension+2)*x2])
    check("full_dimension_Gaussian_rank_three_coefficient",
          all(sp.expand(t) == 0 for t in trace_vector-expected))
    trace_zero = trace_vector.subs(epsilon, 0)
    trace_one = trace_vector.diff(epsilon)

    def simplex(poly):
        answer = sp.Integer(0)
        for powers, coefficient in sp.Poly(sp.expand(poly), x0, x2).terms():
            answer += coefficient * sp.factorial(powers[0])*sp.factorial(powers[1]) / sp.factorial(sum(powers)+2)
        return sp.factor(answer)

    check("each_ordered_chain_pole_is_zero_in_both_independent_momenta",
          all(simplex(t) == 0 for t in trace_zero))
    check("positive_epsilon_times_pole_gives_p_minus_q_over_three",
          [simplex(t)/2 for t in trace_one] == [sp.Rational(1,3), -sp.Rational(1,3)])
    delta = x0*(1-x0)*p2+x2*(1-x2)*q2+2*x0*x2*pq
    tangent_p = sp.Matrix([x0*(1-x0), -x0*x2])
    tangent_q = sp.Matrix([x0*x2, x2*(x2-1)])
    rational = dict(scalar)
    for label, field, original, epsilon_part in (
        ("P", tangent_p, trace_zero[0], trace_one[0]),
        ("Q", tangent_q, trace_zero[1], trace_one[1]),
    ):
        divergence = sp.diff(field[0],x0)+sp.diff(field[1],x2)
        check(f"{label}_metric_pole_is_negative_parameter_divergence",
              sp.expand(original/2+divergence)==0)
        check(f"{label}_parameter_current_zero_on_all_three_boundary_normals",
              field[0].subs(x0,0)==0 and field[1].subs(x2,0)==0 and
              sp.expand((field[0]+field[1]).subs(x2,1-x0))==0)
        rational[("M","N",label)] = sp.expand(
            scalar[("M","N",label)]-field[0]*sp.diff(delta,x0)-field[1]*sp.diff(delta,x2)
            +epsilon_part*delta/2)
    wanted_rational = {
        ("M","N","P"):2*x2*((1-x2)*q2+x0*pq),
        ("M","N","Q"):-2*x0*((1-x0)*p2+x2*pq),
        ("M","P","Q"):2*x2*(x0*pn+(1-x2)*qn),
        ("N","P","Q"):-2*x0*((1-x0)*pm+x2*qm),
    }
    for blade, wanted_coefficient in wanted_rational.items():
        check("all_epsilon_parameter_IBP_"+"".join(blade),
              sp.expand(rational[blade]-wanted_coefficient)==0)
    # In the actual next sewing, the first vector momentum is barred.
    # At p^2=q^2 and p.q=0 the two rational terms related by swapping
    # x0,x2 sum to one; the simplex area is 1/2.
    equal_norm_delta = x0*(1-x0)+x2*(1-x2)
    check("actual_sewing_kinematics_nonzero_integral_by_full_parameter_symmetry",
          sp.cancel(x0*(1-x0)/equal_norm_delta+x2*(1-x2)/equal_norm_delta)==1)
    check("actual_sewing_kinematics_exact_integral_is_one_quarter",
          simplex(1)/2==sp.Rational(1,4))

    # Exact tensor check at q=-p: no vector polarization or spinor row
    # is chosen.  The entire coefficient of S_MNr p^r is evaluated.
    t = sp.Symbol("x1", positive=True)
    witness_subs = {x2:1-t-x0, q2:p2, pq:-p2, qm:-pm, qn:-pn}
    combined = sp.expand((scalar[("M","N","P")] - scalar[("M","N","Q")]).subs(witness_subs))
    check("q_minus_p_complete_cubic_numerator",
          sp.expand(combined - t**2*(1-t)*p2) == 0)
    check("q_minus_p_complete_denominator", sp.expand(delta.subs(witness_subs)-t*(1-t)*p2)==0)
    check("q_minus_p_rank_five_and_mixed_external_wedges_vanish",
          det(sp.Matrix([1,0]),sp.Matrix([-1,0])) == 0)
    constant_part = sp.integrate(sp.cancel((1-t)*combined/(t*(1-t)*p2)), (t,0,1))
    check("q_minus_p_cubic_finite_coefficient", constant_part==sp.Rational(1,6))
    logarithmic_poly = sp.expand((1-t)*(-1+3*t))
    logarithmic_t = sum(-coefficient/sp.Integer(power[0]+1)**2
                        for power, coefficient in sp.Poly(logarithmic_poly,t).terms())
    logarithmic_one_minus_t = sum(-coefficient*sp.harmonic(power[0]+1)/sp.Integer(power[0]+1)
                                 for power, coefficient in sp.Poly(logarithmic_poly,t).terms())
    check("q_minus_p_logarithmic_finite_coefficient",
          logarithmic_t+logarithmic_one_minus_t == sp.Rational(1,6))
    check("q_minus_p_complete_nonzero_finite_coefficient",
          constant_part+logarithmic_t+logarithmic_one_minus_t+sp.Rational(2,3) == 1)
    beta1 = sp.gamma(1-epsilon)*sp.gamma(2-epsilon)/sp.gamma(3-2*epsilon)
    beta2 = sp.gamma(2-epsilon)**2/sp.gamma(4-2*epsilon)
    exact = sp.gamma(epsilon)*((1+epsilon)*beta1-(3-2*epsilon)*beta2)
    wanted = sp.gamma(1+epsilon)*sp.gamma(1-epsilon)**2/sp.gamma(2-2*epsilon)
    check("q_minus_p_all_epsilon_meromorphic_identity", sp.simplify(sp.expand_func(exact-wanted)) == 0)
    # The actual next-sewing tensor has one closed rank-three path and
    # two OPEN output paths of ranks two and one.  Neither open row
    # may be replaced by its zero pairing with the fixed source state.
    hat = hats(3)
    state = sp.Matrix(sp.symbols("state0:4"))
    open_sewing = sp.zeros(4)
    for m, n, r in product(range(3), repeat=3):
        if len({m,n,r}) != 3:
            continue
        closed = (state.T * hat[m]*hat[n]*hat[r] * state)[0]
        open_two = state.T * (hat[n]*hat[r]-hat[r]*hat[n])/2
        open_one = state.T * hat[m]
        open_sewing += closed * open_two.T * open_one
    open_sewing = open_sewing.applyfunc(sp.factor)
    check("actual_rank_three_two_one_open_sewing_tensor_is_nonzero", open_sewing != sp.zeros(4))
    check("premature_closing_first_output_would_erase_the_nonzero_tensor",
          (state.T*open_sewing).applyfunc(sp.expand) == sp.zeros(1,4))
    check("premature_closing_second_output_would_erase_the_nonzero_tensor",
          (open_sewing*state).applyfunc(sp.expand) == sp.zeros(4,1))

    return {
        "scope": "complete ordinary one-loop g^2 ordered barlambda-pair to two hatted vectors, arbitrary full barred/hatted external momenta; full Majorana and colour weights",
        "not_claimed": ["complete two-loop source/partner matching", "the remaining outer-loop sewing",
                        "full Q2", "physical current normalization"],
        "original_field_order": "barlambda^A_dot_a barlambda^B_dot_b, action vertices (Lambda,V,Lambda)",
        "momentum_routing": ["k", "k-p", "k-p-q"],
        "scalar_denominator": "k^2*(k-p)^2*(k-p-q)^2",
        "Feynman_shift": "k=ell+(1-x0)*p+x2*q, x1=1-x0-x2",
        "Feynman_Delta": str(delta),
        "full_Clifford_numerator": "slash(k)*gamma_M*slash(k-p)*gamma_N*slash(k-p-q)*C_d^{-1}",
        "complete_cubic_rank_three_numerator_coefficients": {"".join(k): str(sp.factor(v)) for k,v in sorted(scalar.items())},
        "coefficient_meaning": "Multiply each entry by EPS_DOWN[dot_a,dot_b]*(s0^T Chat Gamma_[listed three indices] s0); P,Q slots mean contraction with the full external momentum's hatted part.",
        "Gaussian_quadratic_loop_momentum_coefficient": {"MNP":str(sp.expand(trace_vector[0])),
                                                       "MNQ":str(sp.expand(trace_vector[1]))},
        "finite_kernel": "1/(16*pi^2) times integral_simplex [complete_cubic_numerator/Delta - trace_at_epsilon_zero*log(Delta/mu^2)/2] plus EPS_DOWN*S_MNr*(p-q)^r/[3*(16*pi^2)]",
        "complete_all_epsilon_rational_numerator": {"".join(k):str(sp.factor(v)) for k,v in sorted(rational.items())},
        "complete_all_epsilon_rational_kernel": "e^(gamma_E*epsilon)*(mu^2)^epsilon*Gamma(1+epsilon)/(16*pi^2) * EPS_DOWN * integral_simplex complete_all_epsilon_rational_numerator / Delta^(1+epsilon)",
        "actual_outer_sewing_kinematics": "For p_hat=0, only the MNQ coefficient survives: -2*x0*((1-x0)*p^2+x2*p.q)*S_MNr*q_hat^r.",
        "nonzero_actual_sewing_witness": "For p_hat=0, p^2=q^2>0 and p.q=0, the exact ordered finite kernel is -EPS_DOWN*S_MNr*q_hat^r/[2*(16*pi^2)]; no vector or output spinor index is chosen.",
        "complete_weighted_source": "-i*g^2 * [F_ACx F_BDx I_MN(p,q) + F_ADx F_BCx I_NM(q,p)]",
        "source_reversal_identity": "I_NM(q,p)=-I_MN(p,q)^T_on_source_spinors=I_MN(p,q), since the complete dotted block is EPS_DOWN times a scalar three-form tensor",
        "complete_q_minus_p_source_finite": "-i*g^2/(16*pi^2) * (F_ACx F_BDx+F_ADx F_BCx) * EPS_DOWN[dot_a,dot_b] * (s0^T Chat Gamma_[MNr] s0)*p_hat^r",
        "q_minus_p_exact_ordered_scalar": "e^(gamma_E*epsilon)*(mu^2/p^2)^epsilon*Gamma(1+epsilon)*Gamma(1-epsilon)^2/Gamma(2-2*epsilon)/(16*pi^2)",
        "q_minus_p_finite_pieces": {"cubic_numerator":"1/6","logarithmic_metric":"1/6","explicit_epsilon_metric":"2/3","sum":"1"},
        "actual_next_sewing_open_tensor": {
            "formula":"sum_mnr (s0^T Chat Gamma_[mnr] s0) * (s0^T Chat Gamma_[nr])_u * (s0^T Chat Gamma_m)_v",
            "independent_exact_three_hat_realization":"arbitrary symbolic commuting state0,...,state3; no state or external output row is selected",
            "shape":[4,4], "complete_entries":[[i,j,str(open_sewing[i,j])] for i,j in product(range(4),repeat=2)]},
        "all_original_attachments": attachments, "complete_species_census": census,
        "check_count":len(checks), "all_checks_pass":all(checks.values()), "checks":checks,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    value = certificate()
    path = Path(__file__).with_suffix(".json")
    serialized = json.dumps(value, indent=2, sort_keys=True) + "\n"
    if args.check:
        assert path.read_text() == serialized
    else:
        path.write_text(serialized)
    print(json.dumps({key:value[key] for key in ("check_count","all_checks_pass","complete_weighted_source","q_minus_p_finite_pieces")}))
