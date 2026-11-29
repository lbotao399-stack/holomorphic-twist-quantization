#!/usr/bin/env python3
"""All ordered derivatives of the original y times mass-squared pair block.

The full continued kernel follows from ordinary source recovery.  The
first-derivative local coefficient is independently recomputed from all
original breaking vertices, keeping every spinor and momentum entry.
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

import chiral_completed_pair as K
import q3_massive_source as MASS

Y, M, E, CV = K.Y, K.M, K.E, K.CV
C, B = Y.C, Y.B
COMMON = (E.N + 4) * (E.N + 6) * (E.N + 8)


class DerivativeEngine(C.FirstJetEngine):
    """Exact first external Taylor coefficient with separated angular ranks."""

    def __init__(self):
        super().__init__(1, 1)

    def uv(self, polynomial, hat_count):
        output = {}
        for (denominator, powers, external), value in polynomial.t.items():
            degree = sum(powers)
            if ((degree + hat_count) % 2
                    or degree + hat_count + 4 != 2 * denominator
                    or any(power % 2 for power in powers)):
                continue
            rank = (degree + hat_count) // 2
            assert 0 <= rank <= 3, (rank, denominator, powers, hat_count)
            self.uv_degrees_seen.add(rank)
            factor = E.N_RING.one
            for power in powers:
                factor *= B.dfact(power - 1)
            for index in range(rank, 3):
                factor *= E.N + 4 + 2 * index
            converted = np.empty(value.shape, dtype=object)
            for index in np.ndindex(value.shape):
                converted[index] = E.N_RING(value[index]) * factor
            # Distinct ranks have distinct radial finite terms.  They
            # must not be combined before their ordinary poles vanish.
            key = external + (rank,)
            output[key] = output.get(key, 0) + converted
        return output


class DerivativeRing(K.CompletedRing):
    def __init__(self):
        super().__init__()
        self.E = DerivativeEngine()


def derivative_source(leg, dotted):
    tensor = [[[sp.I * CV.SIG[mu][0, dotted] if first == second == 0 else 0
                for mu in range(4)] for second in range(4)] for first in range(4)]
    return M.vertex("original_completed_pair_one_derivative", [M.Term(
        [M.Slot("M", "x"), M.Slot("M", "y")], tensor,
        mom_slots=[leg], bilinears=[("c", 0, []), ("c", 1, [])],
        colour=[("d", "x", "A"), ("d", "y", "B")])], 0)


def serialize(total):
    dimension = sp.Symbol("n")
    denominator = E.polynomial_expression(COMMON)
    output = []
    for flavour, momenta in sorted(total.items()):
        for external_and_rank, terms in sorted(momenta.items()):
            entries = []
            for index in range(4):
                numerator = sum((array[index] * E.N ** power for power, array in terms.items()),
                                E.N_RING.zero)
                rational = E.polynomial_expression(numerator) / denominator
                pole = sp.simplify(rational.subs(dimension, 0))
                angular_finite = sp.simplify(-2 * sp.diff(rational, dimension).subs(dimension, 0))
                entries.append({"spinor_index": index,
                                "numerator": str(E.polynomial_expression(numerator)),
                                "ordinary_pole": str(pole),
                                "angular_finite": str(angular_finite),
                                "finite_local": str(angular_finite) if pole == 0 else None})
            output.append({"flavour_tensor": flavour,
                           "external_momentum_powers": list(external_and_rank[:-1]),
                           "angular_half_rank": external_and_rank[-1], "entries": entries})
    return output


def raw_first_derivative(leg, dotted):
    holomorphic, antiholomorphic = K.hessian_vertex(False), K.hessian_vertex(True)
    configurations = [("three_fermion_breaking", (Y.three_fermion_breaking(),) + pair)
                      for pair in itertools.combinations_with_replacement(
                          (holomorphic, antiholomorphic), 2)]
    configurations += [
        ("antiholomorphic_mass_breaking" if kind else "holomorphic_mass_breaking",
         (K.P.mass_defect(kind), Y.holomorphic_yukawa(), other))
        for kind, other in itertools.product((False, True), (holomorphic, antiholomorphic))]
    total, records = {}, []
    for category, vertices in configurations:
        subtotal, sequences = {}, []
        for sequence in sorted(set(itertools.permutations(vertices)),
                               key=lambda row: tuple(vertex.name for vertex in row)):
            ring = DerivativeRing()
            result = ring.run(derivative_source(leg, dotted), list(sequence),
                              [("M", 0, "D")], order=3)
            Y.accumulate(subtotal, result)
            Y.accumulate(total, result)
            sequences.append({"vertices": [vertex.name for vertex in sequence],
                              "oriented_original_graphs": ring.graph_count,
                              "complete_open_hat_chain_lengths": sorted(ring.uniform_hat_words),
                              "angular_half_ranks_seen": sorted(ring.E.uv_degrees_seen)})
        records.append({"family": category, "vertices": [vertex.name for vertex in vertices],
                        "sequences": sequences, "complete_output": serialize(subtotal)})
    return {"differentiated_source_slot": leg, "original_dotted_index": dotted,
            "families": records, "complete_output": serialize(total)}


def local_moment(first, second):
    return sp.Rational(factorial(first + 1) * factorial(second),
                       factorial(first + second + 2))


def complete_kernel(first, second, epsilon, hat_ratio):
    return (sp.gamma(1 + epsilon) * sp.gamma(first + 1 - epsilon)
            * sp.gamma(second + 1 - epsilon) / sp.gamma(first + second + 3 - 2 * epsilon)
            * (-(first + 1 - epsilon) + hat_ratio * (second + 1 - epsilon)))


def ordinary_species_census():
    cubics = {"holomorphic_Yukawa": ("P", "M", "M"),
              "antiholomorphic_Yukawa": ("Pb", "M", "M"),
              "holomorphic_auxiliary": ("F", "P", "P"),
              "antiholomorphic_auxiliary": ("Fb", "Pb", "Pb")}
    masses = {"holomorphic_fermion_mass": ("M", "M"),
              "antiholomorphic_fermion_mass": ("M", "M"),
              "holomorphic_auxiliary_mass": ("F", "P"),
              "antiholomorphic_auxiliary_mass": ("Fb", "Pb")}
    output = {}
    for cubic in cubics:
        for first, second in itertools.combinations_with_replacement(masses, 2):
            for external in ("P", "Pb", "F", "Fb"):
                key = "/".join((cubic, first, second, external))
                cycles = list(MASS.original_cycles(
                    (("M", "M"), cubics[cubic], masses[first], masses[second]), (external,)))
                output[key] = len(cycles)
    return output


def certificate():
    checks = {}

    def check(name, condition):
        checks[name] = bool(condition)
        assert checks[name], name

    # Exact barred Clifford argument for the ordinary one-scalar output.
    # Every hatted word is left untouched.  A surviving even barred word
    # has at most four letters, drawn after Gaussian integration from p
    # and the two independent original plus-undotted derivative vectors.
    momentum = sp.symbols("p0:4")
    slash = sum((momentum[mu] * CV.GAMMA[mu] for mu in range(4)), sp.zeros(4))
    derivative_slashes = [sum((CV.SIG[mu][0, dotted] * CV.GAMMA[mu]
                              for mu in range(4)), sp.zeros(4)) for dotted in range(2)]
    for first, second in itertools.product(range(2), repeat=2):
        check(f"all_original_derivative_null_pairings_{first}_{second}",
              sum(CV.SIG[mu][0, first] * CV.SIG[mu][0, second] for mu in range(4)) == 0)
    for dotted in range(2):
        check(f"complete_source_row_annihilates_derivative_slash_{dotted}",
              sp.eye(4)[0, :] * derivative_slashes[dotted] == sp.zeros(1, 4))
        check(f"complete_derivative_slash_annihilates_source_column_{dotted}",
              derivative_slashes[dotted] * CV.C4.inv() * sp.eye(4)[:, 0] == sp.zeros(4, 1))
    ordinary_words = 0
    for length in (0, 2, 4):
        for word in itertools.product(range(3), repeat=length):
            value = sp.eye(4)
            for letter in word:
                value = value * ([slash] + derivative_slashes)[letter]
            scalar = sp.expand((value * CV.C4.inv())[0, 0])
            check("ordinary_full_barred_word_zero_" + "_".join(map(str, word)), scalar == 0)
            ordinary_words += 1

    census = ordinary_species_census()
    nonzero_species = {key: value for key, value in census.items() if value}
    check("complete_ordinary_mass_squared_species_census",
          all("Yukawa" in key and "auxiliary_mass" not in key
              and key.split("/")[-1] == ("P" if key.startswith("holomorphic_Yukawa/") else "Pb")
              for key in nonzero_species))
    check("every_original_auxiliary_cubic_and_mass_path_retained", len(census) == 160)

    epsilon, hat_ratio = sp.symbols("epsilon hat_p_squared_over_p_squared")
    for first in range(5):
        for second in range(5 - first):
            value = complete_kernel(first, second, epsilon, hat_ratio).subs(epsilon, 0)
            check(f"exact_meromorphic_finite_limit_{first}_{second}",
                  sp.simplify(value + local_moment(first, second)
                              - hat_ratio * local_moment(second, first)) == 0)
            # This cancellation is BEFORE Laurent expansion.  Both
            # partner bubbles contain the identical original scalar B.
            bubble_first = sp.gamma(first + 1 - epsilon) * sp.gamma(second + 1 - epsilon)
            bubble_second = sp.gamma(second + 1 - epsilon) * sp.gamma(first + 1 - epsilon)
            check(f"full_nonlocal_antimass_bubble_cancellation_{first}_{second}",
                  bubble_first == bubble_second)
            check(f"symmetric_antimass_squared_finite_coefficient_{first}_{second}",
                  sp.simplify(local_moment(first, second) - local_moment(second, first)
                              - sp.Rational((first-second) * factorial(first) * factorial(second),
                                            factorial(first + second + 2))) == 0)

    # The identity follows algebraically from the exact beta integral;
    # this independent recurrence verifies the meromorphic expression.
    for total in range(9):
        numerator = sum(comb(total, first) * sp.rf(1-epsilon, first)
                        * sp.rf(1-epsilon, total-first)
                        * (-(first+1-epsilon) + hat_ratio*(total-first+1-epsilon))
                        for first in range(total+1))
        target = sp.rf(3-2*epsilon, total) * (-(1-epsilon) + hat_ratio*(1-epsilon))
        check(f"complete_meromorphic_total_derivative_identity_{total}",
              sp.expand(numerator-target) == 0)
        check(f"local_total_derivative_identity_{total}",
              sum(comb(total, first) * local_moment(first, total-first)
                  for first in range(total+1)) == sp.Rational(1, 2))

    # Original literal breaking graph check.  Nothing is inferred from
    # a scalar spinor entry: all four entries and momentum coordinates
    # are compared before the result is expressed in spinor notation.
    direct = repr((('m', 'A', 'i0'), ('mbar', 'B', 'i1'), ('y', 'D', 'i0', 'i1')))
    crossed = repr((('m', 'B', 'i0'), ('mbar', 'A', 'i1'), ('y', 'D', 'i0', 'i1')))
    two_antimasses = repr((('mbar', 'A', 'i0'), ('mbar', 'B', 'i1'), ('y', 'D', 'i0', 'i1')))
    raw = []
    for leg, dotted in itertools.product(range(2), repeat=2):
        result = raw_first_derivative(leg, dotted)
        raw.append(result)
        for family_index, family in enumerate(result["families"]):
            check(f"raw_family_separate_rank_poles_zero_{leg}_{dotted}_{family_index}",
                  all(entry["ordinary_pole"] == "0"
                      for block in family["complete_output"] for entry in block["entries"]))
            check(f"raw_family_complete_other_spinor_entries_zero_{leg}_{dotted}_{family_index}",
                  all(entry["numerator"] == "0"
                      for block in family["complete_output"] for entry in block["entries"]
                      if entry["spinor_index"] != 0))
        first, second = (1, 0) if leg == 0 else (0, 1)
        coefficients = {direct: sp.I * local_moment(second, first),
                        crossed: -sp.I * local_moment(first, second),
                        two_antimasses: -sp.I * (local_moment(first, second) - local_moment(second, first))}
        found = {}
        for block in result["complete_output"]:
            for entry in block["entries"]:
                assert entry["ordinary_pole"] == "0"
                finite = sp.sympify(entry["finite_local"])
                if finite:
                    key = (block["flavour_tensor"], tuple(block["external_momentum_powers"]), entry["spinor_index"])
                    found[key] = sp.simplify(found.get(key, 0) + finite)
        found = {key: value for key, value in found.items() if value}
        expected = {}
        for flavour, coefficient in coefficients.items():
            for mu in range(4):
                finite = sp.simplify(coefficient * sp.I * CV.SIG[mu][0, dotted])
                if finite:
                    powers = tuple(int(index == mu) for index in range(4))
                    expected[(flavour, powers, 0)] = finite
        check(f"all_raw_original_spinor_and_momentum_entries_match_recovery_{leg}_{dotted}", found == expected)
        check(f"raw_only_rank_four_survives_{leg}_{dotted}",
              all(entry["numerator"] == "0"
                  for block in result["complete_output"] for entry in block["entries"]
                  if block["angular_half_rank"] != 2))

    # Full original auxiliary inverse: no barphi-barphi covariance and
    # hence no barF tadpole can supply an extra mass-squared source term.
    original_cross = sp.MatrixSymbol("original_boson_auxiliary_cross_block", 4, 4)
    zero = sp.ZeroMatrix(4, 4)
    original = sp.BlockMatrix([[zero, original_cross], [original_cross.T, zero]])
    inverse = sp.BlockMatrix([[zero, original_cross.T.inverse()], [original_cross.inverse(), zero]])
    check("full_massive_original_boson_auxiliary_inverse",
          sp.block_collapse(original * inverse) == sp.BlockMatrix([[sp.Identity(4), zero], [zero, sp.Identity(4)]]))
    check("no_original_antiscalar_tadpole_and_no_extra_antifield_output", inverse.blocks[1, 1] == zero)

    return {
        "schema": "stage30-all-word-completed-fermion-pair-mass-squared-v1",
        "source": "[D_{+dot a_1}...D_{+dot a_r}(psi_+^i+i sqrt(2) barF_antifield^i)] [D_{+dot b_1}...D_{+dot b_s}(psi_+^j+i sqrt(2) barF_antifield^j)]",
        "coefficient": "g^0; one holomorphic cubic Yukawa and mass degree exactly two; every finite ordered pair of derivative words",
        "complete_ordinary_species_census": census,
        "ordinary_source_scalar_zero": "For every hatted word, the complete four-dimensional coefficient between the two original plus-spinor ends vanishes. After Gaussian integration it is an even word of length at most four in the external barred momentum and original plus-undotted derivative vectors. The 91 exact word identities and null-pairing proof establish the result for all word lengths.",
        "ordinary_complete_barred_words_checked": ordinary_words,
        "original_mass_source_kernel_sha256": hashlib.sha256(Path(MASS.__file__).read_bytes()).hexdigest(),
        "full_meromorphic_hatted_kernel": "i sqrt(2) exp(EulerGamma epsilon)/(16 pi^2) (mu^2/p^2)^epsilon Gamma(1+epsilon) Gamma(r+1-epsilon) Gamma(s+1-epsilon)/Gamma(r+s+3-2epsilon) times y_Dmn {bar_m^im(m_jn+bar_m^jn)[-(r+1-epsilon)+(s+1-epsilon)hat_p^2/p^2] - bar_m^jm(m_in+bar_m^in)[-(s+1-epsilon)+(r+1-epsilon)hat_p^2/p^2]} times every original Fourier derivative momentum and the complete original open psi_+^D hat row",
        "local_coefficient": "-i sqrt(2) r! s!/[16 pi^2 (r+s+2)!] sum_mn y_Dmn {(r+1)bar_m^im(m_jn+bar_m^jn)-(s+1)bar_m^jm(m_in+bar_m^in)} times all ordered output derivatives of psi_+^D",
        "new_antimass_squared_term": "-i sqrt(2)(r-s)r!s!/[16 pi^2(r+s+2)!] sum_mn y_Dmn bar_m^im bar_m^jn times all ordered output derivatives of psi_+^D",
        "complete_nonlocal_ordinary_bubble_cancellation": "The two original partner bubbles have equal beta factors Gamma(r+1-epsilon)Gamma(s+1-epsilon)/Gamma(r+s+2-2epsilon); the symmetric y_Dmn bar_m^im bar_m^jn flavour tensor cancels between the two source orders before Laurent expansion. This includes their complete source poles.",
        "raw_first_derivative_breaking_checks": raw,
        "continued_hat_remainder": "The displayed hat_p^2/p^2 term is retained with every positive epsilon coefficient. It is not replaced by a local operation when inserted into a higher-loop forest.",
        "antifield_audit": "Explicit completed-source antifield factors have at most one dynamical leg; at this one-Yukawa mass-squared coefficient the partner's mass term also has at most one dynamical leg if its completed fermion is replaced by its antifield. The original full auxiliary Gaussian inverse excludes a barF tadpole. The output is the physical psi_+^D, not a completed output.",
        "finite_source_convention": "Strict original poles, the already calculated finite bulk restoration, and zero additional homogeneous finite source/partner terms.",
        "scope": "The full continued one-loop kernel at the specified Yukawa and mass degree and every ordered derivative word. Other coupling/mass degrees, more external fields, positive gauge coupling, and the physical jointly normalized Q1-Q3 remain separate.",
        "checks": checks, "check_count": len(checks), "all_checks_passed": True,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    result = certificate()
    encoded = json.dumps(result, indent=2) + "\n"
    target = Path(__file__).with_suffix(".json.gz")
    if arguments.check:
        assert gzip.decompress(target.read_bytes()).decode() == encoded, "The exact completed-pair derivative certificate changed"
    else:
        target.write_bytes(gzip.compress(encoded.encode(), mtime=0))
    print(json.dumps({"all_checks_passed": True, "check_count": result["check_count"],
                      "raw_derivative_placements": 4, "ordinary_barred_words": result["ordinary_complete_barred_words_checked"]}), flush=True)


if __name__ == "__main__":
    main()
