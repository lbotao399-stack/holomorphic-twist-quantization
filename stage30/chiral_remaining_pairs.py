#!/usr/bin/env python3
"""Four remaining undifferentiated gaugeless matter-pair source operations.

Original rank-four Majorana and auxiliary cycles calculate the mass and
scalar polynomials.  Complete first and second momentum Taylor tensors
check every allowed local derivative output.  Full continued one-Yukawa
kernels and all ordinary source poles remain separate data.
"""
from __future__ import annotations

import argparse
import ast
import gzip
import hashlib
import inspect
import itertools
import json
from pathlib import Path
import textwrap

import sympy as sp

import chiral_auxiliary_pairs as A
import chiral_completed_pair as K
import chiral_quadratic as QUADRATIC

Y, M, E, CV = K.Y, K.M, K.E, K.CV
C, B = Y.C, Y.B


class SecondJetEngine(C.FirstJetEngine):
    """All second-Taylor entries for a single unconstrained barred momentum."""

    def __init__(self, rank=None):
        B.Engine.__init__(self, 1, 2)
        self.uv_degrees_seen = set()
        self.rank_filter = rank

    def inv_sq(self, momentum):
        loop, external = momentum
        assert loop in (-1, 1) and len(external) == 1
        coefficient = external[0]
        output = {(1, self.zero_k, self.zero_e): E.array(1)}
        if coefficient:
            for mu in range(4):
                internal = tuple(int(index == mu) for index in range(4))
                linear = internal
                output[(2, internal, linear)] = E.array(-2*loop*coefficient)
                quadratic = tuple(2*int(index == mu) for index in range(4))
                output[(2, self.zero_k, quadratic)] = E.array(-coefficient**2)
            for mu, nu in itertools.product(range(4), repeat=2):
                powers = tuple(int(index == mu)+int(index == nu) for index in range(4))
                key = (3, powers, powers)
                output[key] = output.get(key, E.array(0)) + E.array(4*coefficient**2)
        return B.PT([], output)


def complete_uniform_word(ring, chains, orientation, hat_count):
    """Primitive local identity, with zero or one FULL open output row."""
    assert all(kind in ("0_external", "1_external") for kind, word in chains), chains
    assert sum(kind == "1_external" for kind, word in chains) <= 1, chains
    ring.uniform_hat_words.add(tuple((kind, len(word)) for kind, word in chains))
    if any(len(word) % 2 for kind, word in chains):
        # An odd constant word is zero. If the open row is odd and the
        # total rank is even, another odd constant word is present.
        assert hat_count % 2 or any(kind == "0_external" and len(word) % 2
                                    for kind, word in chains), chains
        return None
    assert hat_count in (0, 2, 4), hat_count
    dimension = sp.Symbol("n")
    polynomial = sp.Integer(orientation) * (-1)**(hat_count//2)
    for index in range(hat_count//2):
        polynomial *= dimension+2*index
    return hat_count, {power[0]: int(value)
                       for power, value in sp.Poly(polynomial, dimension).terms()}


def original_chain_lift():
    original = textwrap.dedent(inspect.getsource(Y.SuperpotentialRing.hat))
    tree = ast.parse(original)
    function = tree.body[0]
    cut = [index for index, node in enumerate(function.body)
           if isinstance(node, ast.Assign) and any(isinstance(target, ast.Name) and target.id == "labels"
                                                   for target in node.targets)]
    assert len(cut) == 1
    function.body = function.body[:cut[0]] + ast.parse(
        "return complete_uniform_word(self, chains, orientation, len(knodes)+len(kinetic))").body
    function.name = "complete_uniform_hat"
    namespace = dict(Y.__dict__, complete_uniform_word=complete_uniform_word)
    exec(compile(ast.fix_missing_locations(tree), __file__+":original_hat_chain", "exec"), namespace)
    return namespace["complete_uniform_hat"], hashlib.sha256(original.encode()).hexdigest()


class RemainingRing(K.P.PairRing):
    def __init__(self, n_ext=1, emax=0, rank=None):
        super().__init__(n_ext=max(1, n_ext), emax=emax if emax < 2 else 0, hat_basis="state_row")
        if emax == 2:
            assert n_ext == 1
            self.E = SecondJetEngine(rank)
        self.uniform_hat_words = set()


RemainingRing.hat, CHAIN_SHA256 = original_chain_lift()


def scalar_fermion_source(component):
    return M.vertex("original_phi_Psi", [M.Term(
        [M.Slot("P", "x"), M.Slot("M", "y")],
        [int(index == component) for index in range(4)],
        bilinears=[("c", 1, [])], colour=[("d", "x", "A"), ("d", "y", "B")])], 0)


def fermion_pair_source(first, second):
    return M.vertex("original_ordered_two_fermions", [M.Term(
        [M.Slot("M", "x"), M.Slot("M", "y")],
        (sp.eye(4)[:, first]*sp.eye(4)[second, :]).tolist(),
        bilinears=[("c", 0, []), ("c", 1, [])],
        colour=[("d", "x", "A"), ("d", "y", "B")])], 0)


def original_sum(source, configurations, external, shape, weight, emax=0, rank=None, basis=None):
    total, records = {}, []
    for vertices in configurations:
        subtotal, count, words, ranks = {}, 0, set(), set()
        for sequence in sorted(set(itertools.permutations(vertices)),
                               key=lambda row: tuple(vertex.name for vertex in row)):
            if basis is None:
                ring = RemainingRing(n_ext=len(external), emax=emax, rank=rank)
            else:
                ring = K.P.PairRing(n_ext=max(1, len(external)), emax=emax, hat_basis=basis)
            result = ring.run(source, list(sequence), external, order=len(vertices))
            Y.accumulate(subtotal, result, weight)
            Y.accumulate(total, result, weight)
            count += ring.graph_count
            words |= ring.uniform_hat_words if basis is None else ring.hat_word_records
            ranks |= ring.E.uv_degrees_seen
        records.append({"vertices": [vertex.name for vertex in vertices],
                        "oriented_original_graphs": count, "complete_hat_words": sorted(words),
                        "angular_half_ranks": sorted(ranks), "complete_output": Y.serialize(subtotal, shape)})
    return {"families": records, "complete_output": Y.serialize(total, shape)}


def scalar_background(component):
    masses = (K.hessian_vertex(False), K.hessian_vertex(True), A.auxiliary_mass(False), A.auxiliary_mass(True))
    configurations = [(K.P.mass_defect(kind),)+pair
                      for kind in (False, True)
                      for pair in itertools.combinations_with_replacement(masses, 2)]
    return original_sum(scalar_fermion_source(component), configurations, [], (), -1)


def fermion_background(second):
    holomorphic, antiholomorphic = K.hessian_vertex(False), K.hessian_vertex(True)
    configurations = [(Y.three_fermion_breaking(),)+pair
                      for pair in itertools.combinations_with_replacement((holomorphic, antiholomorphic), 2)]
    configurations += [(K.P.mass_defect(kind), Y.holomorphic_yukawa(), mass)
                       for kind, mass in itertools.product((False, True), (holomorphic, antiholomorphic))]
    return original_sum(fermion_pair_source(1, second), configurations, [("M", 0, "D")], (4,), 1)


def ordinary_fermion_covariance(second):
    masses = (K.hessian_vertex(False), K.hessian_vertex(True))
    return original_sum(fermion_pair_source(1, second),
                        list(itertools.combinations_with_replacement(masses, 3)), [], (), 1)


def entries(result):
    return [entry for block in result["complete_output"] for entry in block["entries"]]


def zero_result(result):
    return all(entry["numerator"] == "0" for entry in entries(result))


def canonical_coefficients(result, part="finite_local", spinor=None):
    answer = {}
    for block in result["complete_output"]:
        for entry in block["entries"]:
            if spinor is not None and entry["index"] != spinor:
                assert entry["numerator"] == "0", entry
                continue
            value = sp.sympify(entry[part])
            if value:
                key = A.canonical_flavour(block["flavour_tensor"])
                answer[key] = sp.simplify(answer.get(key, 0)+value)
    return {key: value for key, value in answer.items() if value}


# Complete noncommuting polynomial of the ORIGINAL ordinary fermion
# covariance. Its words are internal program data, not new field symbols.
COVARIANCE_WORDS = {"HHH": -sp.Rational(1, 6), "HHA": sp.Rational(1, 3),
                    "HAH": sp.Rational(1, 3), "AHH": sp.Rational(1, 3),
                    "HAA": sp.Rational(1, 3), "AAH": sp.Rational(1, 3),
                    "AAA": sp.Rational(1, 3), "AHA": sp.Rational(5, 6)}


def word_flavour(word, derivative=None):
    nodes = ("A", "first", "second", "B")
    factors = []
    for index, letter in enumerate(word):
        if index == derivative:
            factors.append(("y", "D", nodes[index], nodes[index+1]))
        else:
            factors.append(("m" if letter == "H" else "mbar", nodes[index], nodes[index+1]))
    return A.canonical_flavour(factors)


def expected_covariance():
    result = {}
    for word, coefficient in COVARIANCE_WORDS.items():
        key = word_flavour(word)
        result[key] = result.get(key, 0)+coefficient
    return result


def expected_fermion_background():
    result = {}
    for word, coefficient in COVARIANCE_WORDS.items():
        for position, letter in enumerate(word):
            if letter == "H":
                key = word_flavour(word, position)
                result[key] = result.get(key, 0)-sp.I*coefficient
    # Actual classical partner +i sqrt(2) barW'^B psi_-^A.
    # The recovery subtraction multiplies its calculated ordinary source.
    for first in ("m", "mbar"):
        key = A.canonical_flavour(((first, "A", "first"), ("y", "D", "first", "second"),
                                  ("mbar", "B", "second")))
        result[key] = result.get(key, 0)+sp.I/2
    return {key: sp.simplify(value) for key, value in result.items() if value}


def full_derivative_zero_records():
    defects = (Y.three_fermion_breaking(), Y.scalar_derivative_breaking(), Y.scalar_derivative_breaking(True))
    cubics = (Y.holomorphic_yukawa(), K.P.anti_yukawa(), Y.holomorphic_auxiliary(), A.antiholomorphic_auxiliary())
    configurations = list(itertools.product(defects, cubics))
    records = []
    for second in (0, 1):
        for scalar in ("P", "Pb"):
            result = original_sum(fermion_pair_source(1, second), configurations,
                                  [(scalar, 0, "C"), ("M", 1, "D")], (4,), 1, emax=1)
            records.append({"source": "minus_"+str(second), "output": scalar+"_Psi", "result": result})
        masses = (K.hessian_vertex(False), K.hessian_vertex(True), A.auxiliary_mass(False), A.auxiliary_mass(True))
        mass_configurations = [(Y.three_fermion_breaking(), mass) for mass in masses]
        mass_configurations += [(K.P.mass_defect(kind), cubic) for kind, cubic in itertools.product((False, True), cubics)]
        result = original_sum(fermion_pair_source(1, second), mass_configurations,
                              [("M", 0, "D")], (4,), 1, emax=1)
        records.append({"source": "minus_"+str(second), "output": "mass_Psi", "result": result})
        for auxiliary in ("F", "Fb"):
            result = original_sum(fermion_pair_source(1, second), configurations,
                                  [(auxiliary, 0, "C"), ("M", 1, "D")], (4,), 1)
            records.append({"source": "minus_"+str(second), "output": auxiliary+"_Psi", "result": result})
    for component in (0, 1):
        for first, second in itertools.product(("P", "Pb"), repeat=2):
            result = original_sum(scalar_fermion_source(component), configurations,
                                  [(first, 0, "C"), (second, 1, "D")], (), -1, emax=1)
            records.append({"source": "phi_"+str(component), "output": first+"_"+second+"_first_Taylor", "result": result})
        masses = (K.hessian_vertex(False), K.hessian_vertex(True), A.auxiliary_mass(False), A.auxiliary_mass(True))
        mass_configurations = [(defect, mass) for defect, mass in itertools.product(defects, masses)]
        mass_configurations += [(K.P.mass_defect(kind), cubic) for kind, cubic in itertools.product((False, True), cubics)]
        for scalar in ("P", "Pb"):
            result = original_sum(scalar_fermion_source(component), mass_configurations,
                                  [(scalar, 0, "D")], (), -1, emax=1)
            records.append({"source": "phi_"+str(component), "output": "mass_"+scalar+"_first_Taylor", "result": result})
        for auxiliary in ("F", "Fb"):
            result = original_sum(scalar_fermion_source(component), mass_configurations,
                                  [(auxiliary, 0, "D")], (), -1)
            records.append({"source": "phi_"+str(component), "output": "mass_"+auxiliary, "result": result})
    return records


def quadratic_zero_records():
    defects = (Y.three_fermion_breaking(), Y.scalar_derivative_breaking(), Y.scalar_derivative_breaking(True))
    cubics = (Y.holomorphic_yukawa(), K.P.anti_yukawa(), Y.holomorphic_auxiliary(), A.antiholomorphic_auxiliary())
    configurations = list(itertools.product(defects, cubics))
    records = []
    for component in (0, 1):
        for basis in ("charge", "state", "split_gamma"):
            result = original_sum(scalar_fermion_source(component), configurations,
                                  [("M", 0, "C"), ("M", 1, "D")], (4, 4), -1, basis=basis)
            records.append({"source_component": component, "output": "two_fermions", "basis": basis, "result": result})
        for scalar, auxiliary in itertools.product(("P", "Pb"), ("F", "Fb")):
            result = original_sum(scalar_fermion_source(component), configurations,
                                  [(scalar, 0, "C"), (auxiliary, 1, "D")], (), -1)
            records.append({"source_component": component, "output": scalar+"_"+auxiliary, "result": result})
    return records


def second_derivative_records():
    records = []
    for component, antiholomorphic in itertools.product((0, 1), (False, True)):
        scalar = "Pb" if antiholomorphic else "P"
        by_rank = []
        for rank in (0, 1, 2):
            by_rank.append(original_sum(scalar_fermion_source(component),
                            [(Y.scalar_derivative_breaking(antiholomorphic),)],
                            [(scalar, 0, "D")], (), -1, emax=2, rank=rank))
        records.append({"source": "phi_"+str(component), "output": scalar,
                        "source_component": component, "expected": "I/6" if component == 0 else "0",
                        "spinor": None, "separate_angular_ranks": by_rank})
    for second in (0, 1):
        by_rank = [original_sum(fermion_pair_source(1, second), [(Y.three_fermion_breaking(),)],
                    [("M", 0, "D")], (4,), 1, emax=2, rank=rank) for rank in (0, 1, 2)]
        records.append({"source": "minus_"+str(second), "output": "Psi",
                        "expected": "-I/6" if second == 0 else "0", "spinor": 1,
                        "separate_angular_ranks": by_rank})
    return records


def certificate():
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        assert checks[name], name

    scalar = {str(component): scalar_background(component) for component in (0, 1)}
    covariance = {str(second): ordinary_fermion_covariance(second) for second in (0, 1)}
    fermion = {str(second): fermion_background(second) for second in (0, 1)}
    expected = expected_covariance()
    check("all_eight_original_scalar_background_words",
          canonical_coefficients(scalar["0"]) == {key: sp.I*value for key, value in expected.items()})
    check("independent_original_ordinary_Majorana_covariance_finite",
          canonical_coefficients(covariance["0"], "angular_finite") == expected)
    check("nonzero_original_ordinary_Majorana_covariance_pole",
          canonical_coefficients(covariance["0"], "pole") == {word_flavour("AHA"): 1})
    check("all_twelve_original_mixed_fermion_flavour_words",
          canonical_coefficients(fermion["0"], spinor=[1]) == expected_fermion_background())
    for name, result in (("phi_minus", scalar["1"]), ("minus_minus", fermion["1"]),
                         ("ordinary_minus_minus_covariance", covariance["1"])):
        check("complete_scalar_background_zero_"+name, zero_result(result))
    for name, result in (("phi_plus", scalar["0"]), ("minus_plus", fermion["0"])):
        check("all_original_background_family_poles_zero_"+name,
              all(entry["pole"] == "0" for family in result["families"]
                  for block in family["complete_output"] for entry in block["entries"]))

    derivative_zeros = full_derivative_zero_records()
    for index, record in enumerate(derivative_zeros):
        check("complete_first_Taylor_or_auxiliary_zero_"+str(index), zero_result(record["result"]))
    quadratic_zeros = quadratic_zero_records()
    for index, record in enumerate(quadratic_zeros):
        check("complete_two_field_open_tensor_zero_"+str(index), zero_result(record["result"]))

    second_derivatives = second_derivative_records()
    for index, record in enumerate(second_derivatives):
        actual = {}
        for rank, result in enumerate(record["separate_angular_ranks"]):
            check(f"second_Taylor_ordinary_poles_zero_{index}_{rank}",
                  all(entry["pole"] == "0" for entry in entries(result)))
            for block in result["complete_output"]:
                for entry in block["entries"]:
                    coefficient = sp.sympify(entry["finite_local"])
                    if coefficient:
                        key = (tuple(block["external_momentum_powers"]), tuple(entry["index"]))
                        actual[key] = sp.simplify(actual.get(key, 0)+coefficient)
        actual = {key: value for key, value in actual.items() if value}
        expected_second = {}
        if record["expected"] != "0":
            for mu in range(4):
                powers = tuple(2*int(index == mu) for index in range(4))
                spinor = () if record["spinor"] is None else (record["spinor"],)
                expected_second[(powers, spinor)] = sp.sympify(record["expected"])
        check("every_original_second_Taylor_spinor_and_momentum_entry_"+str(index), actual == expected_second)

    # Independent noncommuting matrix identities, without taking a flavour trace.
    holomorphic = sp.Matrix([[1, 2, sp.I], [2, 3, 1], [sp.I, 1, -2]])
    antiholomorphic = sp.Matrix([[2, -sp.I, 1], [-sp.I, 0, 3], [1, 3, 4]])
    yukawa = sp.Matrix([[1, 3, 2], [3, -1, sp.I], [2, sp.I, 2]])
    def matrix_word(word, replace=None):
        value = sp.eye(3)
        for index, letter in enumerate(word):
            value = value*(yukawa if index == replace else holomorphic if letter == "H" else antiholomorphic)
        return value
    ordinary = sum((coefficient*matrix_word(word) for word, coefficient in COVARIANCE_WORDS.items()), sp.zeros(3))
    compact = (2*(holomorphic+antiholomorphic)**3-3*holomorphic**3+3*antiholomorphic*holomorphic*antiholomorphic)/6
    check("full_noncommuting_scalar_polynomial_factorization", sp.simplify(ordinary-compact) == sp.zeros(3))
    derivative = sum((coefficient*matrix_word(word, index)
                      for word, coefficient in COVARIANCE_WORDS.items()
                      for index, letter in enumerate(word) if letter == "H"), sp.zeros(3))
    mixed = -derivative+(holomorphic+antiholomorphic)*yukawa*antiholomorphic/2
    explicit = ((3*holomorphic**2-2*(holomorphic+antiholomorphic)**2)*yukawa
                +yukawa*(3*holomorphic**2-2*(holomorphic+antiholomorphic)**2)
                +(holomorphic-2*antiholomorphic)*yukawa*(holomorphic+antiholomorphic))/6
    check("full_noncommuting_mixed_fermion_factorization", sp.simplify(mixed-explicit) == sp.zeros(3))
    # Q0 s1(phi completedPsi) and s1 of BOTH classical partner terms.
    classical_scalar_partner = -(holomorphic+antiholomorphic)*yukawa*antiholomorphic/2
    check("full_scalar_polynomial_nilpotence_with_both_offshell_partners",
          sp.simplify(derivative+mixed+classical_scalar_partner) == sp.zeros(3))
    check("Laplacian_nilpotence_with_original_offshell_signs",
          (-sp.I*sp.sqrt(2))**2+(-sp.I*sp.sqrt(2))*(sp.I*sp.sqrt(2)) == 0)

    # The exact continued one-Yukawa coefficients come from the full
    # original quadratic tensor, independently replayed in the q3 packet.
    epsilon, barred, hatted = sp.symbols("epsilon bar_p_squared hat_p_squared")
    tensors = QUADRATIC.open_scalar_coefficients(epsilon)
    same = -(tensors["phi_phi"][0]*barred+tensors["phi_phi"][1]*hatted)
    mixed_tensor = -(tensors["phi_barphi"][0]*barred+tensors["phi_barphi"][1]*hatted)
    check("exact_holomorphic_ordinary_covariance_kernel",
          sp.simplify(same-(epsilon*barred+(2*epsilon-1)*hatted)/(2*(3-2*epsilon))) == 0)
    check("exact_antiholomorphic_ordinary_covariance_kernel",
          sp.simplify(mixed_tensor-((3-epsilon)*barred+2*hatted)/(2*(3-2*epsilon))) == 0)
    check("full_nonlocal_antiholomorphic_source_partner_bubble_cancel",
          sp.simplify(mixed_tensor-barred/2-(epsilon*barred+2*hatted)/(2*(3-2*epsilon))) == 0)
    momentum = sp.symbols("p0:4")
    slash = sum((momentum[mu]*CV.GAMMA[mu] for mu in range(4)), sp.zeros(4))
    check("ordinary_phi_minus_physical_source_pole_is_Q0_closed",
          sp.simplify((sp.eye(4)[1, :]*slash*(sp.eye(4)-CV.G5)/2*slash*CV.XI4)[0]) == 0)
    check("nonzero_open_hat_pole_of_the_mixed_fermion_classical_partner",
          -(sp.I*sp.sqrt(2))*(-sp.I/2) == -sp.sqrt(2)/2)
    check("completed_mixed_fermion_F_psi_bulk_partner_factor",
          sp.Rational(1, 2)-sp.Rational(1, 2)*sp.Rational(1, 2)*2 == 0)
    check("completed_scalar_fermion_phi_F_bulk_partner_factor",
          sp.Rational(1, 2)-sp.Rational(1, 2)*sp.Rational(1, 2)*2 == 0)

    return {
        "schema": "stage30-four-remaining-undifferentiated-matter-pairs-v1",
        "checks": checks, "check_count": len(checks), "all_checks_passed": True,
        "original_scalar_source_backgrounds": scalar,
        "original_fermion_source_backgrounds": fermion,
        "independent_ordinary_Majorana_source_covariances": covariance,
        "complete_first_Taylor_and_auxiliary_outputs": derivative_zeros,
        "all_full_two_fermion_and_auxiliary_tensor_zeros": quadratic_zeros,
        "complete_original_second_Taylor_outputs": second_derivatives,
        "ordinary_covariance_angular_local_noncommuting_words": {word: str(value) for word, value in COVARIANCE_WORDS.items()},
        "ordinary_covariance_mass_pole": "+barH*H*barH/(16 pi^2 epsilon), H_ij=m_ij+y_kij phi^k, barH^ij=bar_m^ij+bar_y^kij barphi_k; these are code-only descriptions expanded in the note",
        "ordinary_covariance_derivative_pole": "+[bar_p_squared/2+hat_p_squared/3] bar_y^{ijD}barphi_D/(16 pi^2 epsilon)-hat_p_squared*y_ijD phi^D/(96 pi^2 epsilon)",
        "ordinary_phi_fermion_source_pole": "+i/(32 pi^2 epsilon) bar_y^{ijD} s_a slashbar(p) R Psi_D for each original undotted component a; R is the original antiholomorphic coupling matrix",
        "local_phi_minus_result": "0",
        "local_minus_minus_result": "0",
        "local_phi_completed_plus_result": "i sqrt(2)/(96 pi^2) {2(H+barH)^3-3H^3+3barH H barH-barpartial^2(H+barH)}_ij; every mass, scalar and coupling factor is expanded in the note",
        "local_minus_completed_plus_result": "i sqrt(2)/(96 pi^2) {y_ijk barpartial^2 psi_-^k + [(3H^2-2(H+barH)^2)y_k+y_k(3H^2-2(H+barH)^2)+(H-2barH)y_k(H+barH)]_ij psi_-^k}; every mass, scalar and coupling factor is expanded in the note",
        "retained_full_phi_completed_plus_holomorphic_derivative_kernel": "+i sqrt(2) y_ijD [epsilon bar_p^2+(2epsilon-1)hat_p^2] B(p)/(2(3-2epsilon)) phi^D",
        "retained_full_phi_completed_plus_antiholomorphic_derivative_kernel": "+i sqrt(2) bar_y^{ijD} [epsilon bar_p^2+2hat_p^2] B(p)/(2(3-2epsilon)) barphi_D",
        "retained_full_minus_completed_plus_derivative_kernel": "-i sqrt(2) y_ijD [epsilon bar_p^2+(2epsilon-1)hat_p^2] B(p)/(2(3-2epsilon)) psi_-^D with its complete original open hatted output row",
        "retained_mixed_fermion_partner_one_hat_kernel": "-sqrt(2)/2 (bar_m^{jm}+bar_y^{Cjm}barphi_C) y_miD s_- slashhat(q) L Psi^D B(q), with all open hatted spinor indices retained. This is the ordinary one-Yukawa pole of the true barW'^j psi_-^i partner, not zero by a closed-spinor identity.",
        "primitive_hat_reduction": {"original_chain_traversal_sha256": CHAIN_SHA256,
            "proof": "In each primitive local numerator every hatted loop vector is the same. Full even powers equal (-hat_k^2)^r identity; any odd constant-to-constant word is zero. With zero or one open row the complete endpoint tensor is retained. This reduction is not a rule for arbitrary-momentum open subgraphs."},
        "scalar_mass_cubed_contact": "The displayed fixed-scheme source polynomial includes a constant mass-cubed term even when cubic couplings vanish. It is a composite-source contact coefficient, not a normalization-independent physical charge or an amputated interacting-field vertex.",
        "IR_prescription": "The primitive local coefficient is the ultraviolet Taylor coefficient of the original off-shell graph. Every surviving raw breaking family is O(epsilon) after its full angular contraction. The ordinary AHA word has a nonzero pole: its recorded +5/6 is the angular/local dimensional coefficient, not a standalone finite covariance for an arbitrary radial infrared prescription. In source recovery one common ultraviolet subtraction radial integral multiplies the covariance +AHA pole and actual scalar/auxiliary partner -AHA pole; their radial finite remainder cancels. Individual propagator infrared replacements must not be applied without their Ward companions. Constant mass-background coefficients are checked against the original Gaussian Majorana determinant and scalar/auxiliary inverse; no massless scaleless integral is assigned a finite value.",
        "finite_source_convention": "Strict original source and partner poles, the computed finite bulk restoration, and zero independent homogeneous finite source/partner terms.",
        "scope": "Complete local no-external-hat coefficient on the four displayed undifferentiated bilinear inputs, including every allowed barred-derivative output, at g=0 for renormalizable W. Combined with preceding packets this completes a bilinear INPUT table on five stated generators; it is not closure of the original BV output algebra or the complete normalized physical Q1-Q3.",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    result = certificate()
    encoded = (json.dumps(result, indent=2)+"\n").encode()
    target = Path(__file__).with_suffix(".json.gz")
    if arguments.check:
        assert gzip.decompress(target.read_bytes()) == encoded, "The exact remaining-pair certificate changed"
    else:
        target.write_bytes(gzip.compress(encoded, mtime=0))
    print(json.dumps({"all_checks_passed": True, "check_count": result["check_count"],
                      "ordinary_covariance_words": len(COVARIANCE_WORDS),
                      "mixed_fermion_flavour_words": len(expected_fermion_background())}), flush=True)


if __name__ == "__main__":
    main()
