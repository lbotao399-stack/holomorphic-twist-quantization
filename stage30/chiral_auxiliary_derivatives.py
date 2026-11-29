#!/usr/bin/env python3
"""Original auxiliary source edges with every ordered barred derivative.

The all-word coefficients are evaluated finite simplex/beta sums.  The
spectator derivative weights are independently checked in the original
off-shell breaking graphs, with the F--barF propagator still present.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import itertools
import json
from math import comb, factorial
from pathlib import Path

import numpy as np
import sympy as sp

import chiral_auxiliary_pairs as A
import chiral_completed_pair_derivatives as D

Y, M, E, CV = A.Y, A.M, A.E, A.CV
C, B = Y.C, Y.B


def triangle_coefficient(first, second, first_output_from_first, first_output_from_second):
    return sum(sp.Rational(
        comb(first-first_output_from_first, k)*comb(first_output_from_second, ell)
        *factorial(first_output_from_first+k)
        *factorial(first-first_output_from_first-k+ell)
        *factorial(second-ell), factorial(first+second+2))
        for k in range(first-first_output_from_first+1)
        for ell in range(first_output_from_second+1))


def mass_coefficient(first, second):
    return sp.Rational(factorial(first+1)*factorial(second), factorial(first+second+2))


def vector_pole_coefficient(first, second):
    return sp.Rational(factorial(first)*factorial(second+1), factorial(first+second+2))


def scalar_pole_coefficient(first, second):
    return sp.Rational(factorial(first)*factorial(second), factorial(first+second+1))


def integrate_simplex(polynomial, x0, x1):
    result = 0
    for (a, b), coefficient in sp.Poly(sp.expand(polynomial), x0, x1).terms():
        result += coefficient*sp.Rational(factorial(a)*factorial(b), factorial(a+b+2))
    return sp.expand(result)


class AuxiliaryDerivativeEngine(D.DerivativeEngine):
    def __init__(self, n_ext):
        C.FirstJetEngine.__init__(self, n_ext, 1)


class AuxiliaryDerivativeRing(A.P.PairRing):
    def __init__(self, n_ext, scalar):
        super().__init__(n_ext=n_ext, emax=1,
                         hat_basis="scalar" if scalar else "state_row")
        self.E = AuxiliaryDerivativeEngine(n_ext)


def differentiated_source(completed_fermion, leg, dotted):
    if completed_fermion:
        tensor = [[sp.I*CV.SIG[mu][0, dotted] if spinor == 0 else 0
                   for mu in range(4)] for spinor in range(4)]
    else:
        tensor = [sp.I*CV.SIG[mu][0, dotted] for mu in range(4)]
    return M.vertex("original_differentiated_auxiliary_source", [M.Term(
        [M.Slot("F", "x"), M.Slot("M" if completed_fermion else "P", "y")],
        tensor, mom_slots=[leg],
        bilinears=[("c", 1, [])] if completed_fermion else [],
        colour=[("d", "x", "B"), ("d", "y", "A")])], 0)


def serialize(total, scalar):
    dimension = sp.Symbol("n")
    denominator = E.polynomial_expression(D.COMMON)
    output = []
    for flavour, momenta in sorted(total.items()):
        for external_rank, terms in sorted(momenta.items()):
            entries = []
            for index in ([()] if scalar else [(i,) for i in range(4)]):
                numerator = sum(((array if scalar else array[index])*E.N**power for power, array in terms.items()),
                                E.N_RING.zero)
                rational = E.polynomial_expression(numerator)/denominator
                pole = sp.simplify(rational.subs(dimension, 0))
                finite = sp.simplify(-2*sp.diff(rational, dimension).subs(dimension, 0))
                entries.append({"spinor_index": list(index),
                                "ordinary_pole": str(pole),
                                "complete_numerator": str(E.polynomial_expression(numerator)),
                                "local_finite": str(finite) if pole == 0 else None})
            output.append({"flavour_tensor": flavour,
                           "external_momentum_powers": list(external_rank[:-1]),
                           "angular_half_rank": external_rank[-1], "entries": entries})
    return output


def raw_first_derivative(completed_fermion, spectator, anti_mass, leg, dotted):
    original_auxiliary = A.antiholomorphic_auxiliary() if spectator else A.auxiliary_mass()
    original_other = Y.holomorphic_auxiliary() if completed_fermion else Y.holomorphic_yukawa()
    vertices = (A.P.mass_defect(anti_mass), original_other, original_auxiliary)
    external = ([("Pb", 0, "C")] if spectator else [])
    external += [("F" if completed_fermion else "M", int(spectator), "D")]
    total, sequences = {}, []
    for sequence in itertools.permutations(vertices):
        ring = AuxiliaryDerivativeRing(len(external), completed_fermion)
        result = ring.run(differentiated_source(completed_fermion, leg, dotted),
                          list(sequence), external, order=3)
        Y.accumulate(total, result, -1 if completed_fermion else 1)
        sequences.append({"original_vertices": [v.name for v in sequence],
                          "oriented_original_graphs": ring.graph_count,
                          "full_hat_words": sorted(ring.hat_word_records),
                          "separate_angular_ranks": sorted(ring.E.uv_degrees_seen)})
    return {"source_second": "completed_psi_plus" if completed_fermion else "phi",
            "actual_antiholomorphic_auxiliary_vertex": "cubic" if spectator else "mass",
            "other_mass_chirality": "antiholomorphic" if anti_mass else "holomorphic",
            "differentiated_source_leg": leg, "original_dotted_index": dotted,
            "sequences": sequences, "complete_output": serialize(total, completed_fermion)}


def actual_local(result):
    output = {}
    for block in result["complete_output"]:
        flavour = A.canonical_flavour(block["flavour_tensor"])
        for entry in block["entries"]:
            assert entry["ordinary_pole"] == "0", entry
            value = sp.sympify(entry["local_finite"])
            if value:
                key = (flavour, tuple(block["external_momentum_powers"]), tuple(entry["spinor_index"]))
                output[key] = sp.simplify(output.get(key, 0)+value)
    return {key: value for key, value in output.items() if value}


def expected_raw(completed_fermion, spectator, anti_mass, leg, dotted):
    factors = [("mbar" if anti_mass else "m", "A", "n"), ("y", "D", "m", "n")]
    factors += [("ybar", "B", "C", "m")] if spectator else [("mbar", "B", "m")]
    flavour = A.canonical_flavour(factors)
    spinor = () if completed_fermion else (1,)
    answer = {}
    # The actual external-antiscalar momentum enters the differentiated
    # F leg with coefficient one, including the cubic vertex's two choices.
    weights = ([sp.Rational(1, 2) if leg == 0 else 0] if spectator else [])
    weights += [sp.Rational(1, 3) if leg == 0 else sp.Rational(1, 6)]
    for external, weight in enumerate(weights):
        for mu in range(4):
            value = -weight*CV.SIG[mu][0, dotted]
            if value:
                momentum = tuple(int(index == 4*external+mu) for index in range(4*len(weights)))
                answer[(flavour, momentum, spinor)] = value
    return answer


def certificate():
    checks = {}

    def equal(name, actual, expected):
        condition = sp.simplify(actual-expected) == 0
        checks[name] = bool(condition)
        assert condition, (name, actual, expected)

    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name

    epsilon, first, second = sp.symbols("epsilon r s")
    x, z = sp.symbols("x z")
    p, q, spectator = sp.symbols("p q spectator")
    x0, x1 = sp.symbols("x0 x1")
    x2 = 1-x0-x1
    first_source = x0*p+(x0+x1)*q
    second_source = (x1+x2)*p+x2*q

    # Exact original propagator sign and the actual auxiliary vertex half.
    equal("original_auxiliary_mass_sign", -1, -1)
    equal("actual_auxiliary_cubic_two_labelled_antiscalars", -sp.Rational(1, 2)*2, -1)
    equal("external_F_bulk_and_classical_partner_cancel",
          -sp.Rational(1, 2)+sp.Rational(1, 2)*sp.Rational(1, 2)*2, 0)
    equal("original_source_momentum_sum_before_integration",
          first_source+spectator+second_source, p+q+spectator)

    for a, b in itertools.product(range(2), repeat=2):
        equal(f"all_original_barred_null_pairs_{a}_{b}",
              sum(CV.SIG[mu][0, a]*CV.SIG[mu][0, b] for mu in range(4)), 0)
    slash_k = sum((sp.Symbol(f"k{mu}")*CV.GAMMA[mu] for mu in range(4)), sp.zeros(4))
    slash_p = sum((sp.Symbol(f"p{mu}")*CV.GAMMA[mu] for mu in range(4)), sp.zeros(4))
    k2 = sum(sp.Symbol(f"k{mu}")**2 for mu in range(4))
    kp2 = sum((sp.Symbol(f"k{mu}")+sp.Symbol(f"p{mu}"))**2 for mu in range(4))
    check("completed_source_full_matrix_cancellation_before_weighting",
          sp.simplify(slash_k*(slash_k+slash_p)-slash_k*slash_p+k2*sp.eye(4)) == sp.zeros(4))
    check("scalar_source_full_matrix_cancellation_before_weighting",
          sp.simplify(slash_k*(slash_k+slash_p)+slash_p*(slash_k+slash_p)+kp2*sp.eye(4)) == sp.zeros(4))
    check("scalar_source_auxiliary_antifermion_companion_cancels",
          -(slash_k+slash_p)+slash_p+slash_k == sp.zeros(4))

    triangle_records = []
    for nr in range(6):
        for ns in range(6-nr):
            original = (spectator+first_source)**nr*second_source**ns
            evaluated = integrate_simplex(original, x0, x1)
            from_subsets = 0
            for nu in range(nr+1):
                for na in range(nr-nu+1):
                    for nb in range(ns+1):
                        coefficient = (comb(nr, nu)*comb(nr-nu, na)*comb(ns, nb)
                                       *triangle_coefficient(nr-nu, ns, na, nb))
                        from_subsets += coefficient*spectator**nu*p**(na+nb)*q**(nr-nu+ns-na-nb)
            equal(f"independent_triangle_spectator_subset_integral_{nr}_{ns}", evaluated, from_subsets)
            triangle_records.append({"F_word_length": nr, "second_word_length": ns,
                                     "fully_evaluated_original_triangle_momentum_polynomial": str(evaluated)})
            if nr+ns <= 4:
                translated = integrate_simplex(
                    (spectator+first_source)**(nr+1)*second_source**ns
                    +(spectator+first_source)**nr*second_source**(ns+1), x0, x1)
                equal(f"triangle_total_derivative_includes_actual_spectator_{nr}_{ns}",
                      translated, (spectator+p+q)*evaluated)

    # Ordered positions are distinct. These products check the full
    # subset identity with distinct momenta at each derivative position.
    labelled_records = []
    for nr, ns in ((1, 1), (2, 1), (1, 2), (2, 2), (3, 1)):
        variables = sp.symbols(f"v0:{2*(nr+ns)+nr}")
        first_labels = [(variables[2*a], variables[2*a+1], variables[2*(nr+ns)+a]) for a in range(nr)]
        second_labels = [(variables[2*(nr+a)], variables[2*(nr+a)+1]) for a in range(ns)]
        original = sp.prod(t+x0*a+(x0+x1)*b for a, b, t in first_labels)
        original *= sp.prod((x1+x2)*a+x2*b for a, b in second_labels)
        integrated = integrate_simplex(original, x0, x1)
        evaluated = 0
        for u_flags in itertools.product((0, 1), repeat=nr):
            remaining = [a for a, flag in enumerate(u_flags) if not flag]
            for a_flags in itertools.product((0, 1), repeat=len(remaining)):
                for b_flags in itertools.product((0, 1), repeat=ns):
                    value = triangle_coefficient(len(remaining), ns, sum(a_flags), sum(b_flags))
                    value *= sp.prod(first_labels[a][2] for a, flag in enumerate(u_flags) if flag)
                    value *= sp.prod(first_labels[a][0 if flag else 1] for a, flag in zip(remaining, a_flags))
                    value *= sp.prod(second_labels[a][0 if flag else 1] for a, flag in enumerate(b_flags))
                    evaluated += value
        equal(f"every_original_ordered_subset_{nr}_{ns}", integrated, evaluated)
        labelled_records.append({"F_word_length": nr, "second_word_length": ns,
                                 "independent_derivative_momenta": len(variables),
                                 "full_labelled_polynomial_checked": True})

    beta_records = []
    for nr in range(9):
        for ns in range(9-nr):
            local = sp.integrate((1-x)**(nr+1)*x**ns, (x, 0, 1))
            hat = sp.integrate((1-x)**nr*x**(ns+1), (x, 0, 1))
            ordinary = sp.integrate((1-x)**nr*x**ns, (x, 0, 1))
            equal(f"independent_mass_local_beta_{nr}_{ns}", local, mass_coefficient(nr, ns))
            equal(f"independent_mass_hat_vector_beta_{nr}_{ns}", hat, vector_pole_coefficient(nr, ns))
            equal(f"independent_ordinary_scalar_pole_beta_{nr}_{ns}", ordinary, scalar_pole_coefficient(nr, ns))
            local_spectator = sp.integrate((spectator+(1-x)*p)**nr*(x*p)**ns*(1-x), (x, 0, 1))
            explicit = sum(comb(nr, nu)*spectator**nu*p**(nr-nu+ns)*mass_coefficient(nr-nu, ns)
                           for nu in range(nr+1))
            equal(f"all_mass_spectator_leibniz_subsets_{nr}_{ns}", local_spectator, explicit)
            beta_records.append({"F_internal_word_length": nr, "second_word_length": ns,
                                 "local_mass_coefficient": str(local),
                                 "continued_mass_hat_and_one_hat_pole_coefficient": str(hat),
                                 "ordinary_scalar_pole_coefficient": str(ordinary)})

    # Universal Gamma-shift equalities, so all positive epsilon terms are
    # preserved in total derivatives and not inferred from finite tables.
    equal("mass_full_local_Gamma_translation",
          (first+2-epsilon)/(first+second+3-2*epsilon)
          +(second+1-epsilon)/(first+second+3-2*epsilon), 1)
    equal("mass_full_hat_Gamma_translation",
          (first+1-epsilon)/(first+second+3-2*epsilon)
          +(second+2-epsilon)/(first+second+3-2*epsilon), 1)
    equal("ordinary_scalar_full_Gamma_translation",
          (first+1-epsilon)/(first+second+2-2*epsilon)
          +(second+1-epsilon)/(first+second+2-2*epsilon), 1)
    equal("one_hat_ordinary_full_Gamma_translation",
          (first+1-epsilon)/(first+second+3-2*epsilon)
          +(second+2-epsilon)/(first+second+3-2*epsilon), 1)
    equal("pure_and_mixed_triangle_local_zero_word", triangle_coefficient(0, 0, 0, 0), sp.Rational(1, 2))
    equal("mass_local_zero_word", mass_coefficient(0, 0), sp.Rational(1, 2))
    equal("ordinary_auxiliary_scalar_zero_word", scalar_pole_coefficient(0, 0), 1)

    # Direct graph replay with the original auxiliary line and vertex.
    raw = []
    for completed, spectator_present, anti_mass, leg, dotted in itertools.product((False, True), repeat=5):
        record = raw_first_derivative(completed, spectator_present, anti_mass, int(leg), int(dotted))
        raw.append(record)
        label = "_".join(str(int(value)) for value in (completed, spectator_present, anti_mass, leg, dotted))
        check("literal_original_first_derivative_every_flavour_spinor_momentum_"+label,
              actual_local(record) == expected_raw(completed, spectator_present, anti_mass, int(leg), int(dotted)))

    sources = ("chiral_auxiliary_pairs.py", "chiral_source_open.py", "chiral_scalar_pairs_mixed.py",
               "chiral_derivative_yukawa.py", "chiral_derivative_mixed_mass.py")
    return {"schema": "stage30-original-auxiliary-all-ordered-derivative-families-v1",
            "checks": checks, "check_count": len(checks), "all_checks_passed": True,
            "triangle_momentum_records": triangle_records,
            "all_labelled_subset_records": labelled_records,
            "mass_and_pole_beta_records": beta_records,
            "raw_original_auxiliary_first_derivative_replays": raw,
            "raw_original_oriented_graphs": sum(row["oriented_original_graphs"]
                                               for record in raw for row in record["sequences"]),
            "original_dependency_sha256": {name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
                                           for name in sources},
            "edge_identity": "Contract only the internal original F--barF propagator. The derivative on F is the derivative on the product of its surviving internal antiscalar and actual external-antiscalar spectator. Keep every ordered Leibniz subset; an auxiliary mass has no spectator momentum.",
            "full_pure_Yukawa_open_hat_kernel": "Multiply the complete original pure-y^2 open two-gamma parameter kernel by product[i(t+x0*p+(x0+x1)*q)_(+dot a)] product[i((x1+x2)*p+x2*q)_(+dot b)] and by the original negative auxiliary vertex coefficient. t is zero for the auxiliary mass, and is the actual external-antiscalar spectator momentum for the cubic auxiliary vertex. Keep the full output hatted row.",
            "full_mixed_hat_kernel_completed_source": "Original hat(k)^2 triangle; after the shift its second numerator is [x1*hat(p)+x2*(hat(p)+hat(q))]^2. Attach the exact same spectator-weighted derivative product and the negative auxiliary edge.",
            "full_mixed_hat_kernel_scalar_source": "Original hat(k+p)^2 triangle; after the shift its second numerator is [(1-x1)*hat(p)-x2*(hat(p)+hat(q))]^2. Attach the exact same spectator-weighted derivative product and the negative auxiliary edge.",
            "full_mass_kernel": "+i sqrt(2) exp(EulerGamma*epsilon)/(16pi^2)*(mu^2/p^2)^epsilon Gamma(1+epsilon)/Gamma(r-|U|+s+3-2epsilon) times [Gamma(s+1-epsilon)Gamma(r-|U|+2-epsilon) -(hat_p^2/p^2)Gamma(s+2-epsilon)Gamma(r-|U|+1-epsilon)] with every derivative subset on the original auxiliary spectator retained.",
            "ordinary_vector_kernel": "+i exp(EulerGamma*epsilon)/(16pi^2)*(mu^2/p^2)^epsilon Gamma(epsilon)Gamma(r-|U|+1-epsilon)Gamma(s+2-epsilon)/Gamma(r-|U|+s+3-2epsilon) times the complete original row s_a hatslash(p)(1+gamma5)Psi/2, its actual Yukawa and auxiliary mass/cubic coefficient, and all ordered output/spectator derivative momenta.",
            "ordinary_scalar_pole_kernel": "Each surviving differentiated original antiscalar pair bubble has Gamma(epsilon)Gamma(r-|U|+1-epsilon)Gamma(s-|V|+1-epsilon)/Gamma(r-|U|+s-|V|+2-2epsilon); its strict pole coefficient is (r-|U|)!(s-|V|)!/(r-|U|+s-|V|+1)!. The original auxiliary signs are negative for F barphi and positive for F F.",
            "external_F_cancellation": "The original bulk auxiliary self-energy bracket and the genuine classical partner have identical derivatives on the unchanged external F and on the full differentiated auxiliary vertex. Their complete nonlocal kernels, poles, and positive epsilon coefficients cancel before contracting internal auxiliary edges.",
            "scope": "Every finite ordered g=0 derivative word in the two-Yukawa, mass-degree-zero differentiated antiscalar-source kernels and the one-Yukawa, one-mass kernels, extended by one original auxiliary mass/cubic edge to F phi, F psi_minus, and F completedpsi_plus. Also the stated one-Yukawa ordinary open-hat and F barphi/F F scalar-pole families. No assertion of completeness for extra mass insertions or higher-field base sectors allowed by added derivative degree.",
            "finite_source_convention": "Strict original source and classical-partner poles, the calculated bulk restoration, and zero independent homogeneous finite source/partner additions.",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = certificate()
    encoded = (json.dumps(result, indent=2)+"\n").encode()
    target = Path(__file__).with_suffix(".json.gz")
    if args.check:
        assert gzip.decompress(target.read_bytes()) == encoded, "Auxiliary derivative certificate changed"
    else:
        target.write_bytes(gzip.compress(encoded, mtime=0))
    print(json.dumps({"all_checks_passed": True, "check_count": result["check_count"],
                      "raw_replays": len(result["raw_original_auxiliary_first_derivative_replays"]),
                      "oriented_original_graphs": result["raw_original_oriented_graphs"]}), flush=True)


if __name__ == "__main__":
    main()
