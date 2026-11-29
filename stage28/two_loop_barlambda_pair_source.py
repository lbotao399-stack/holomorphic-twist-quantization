#!/usr/bin/env python3
"""Full-open ordinary barlambda-pair source at one loop.

This is a source-renormalization gate, not a two-loop Q2 evaluator.  The
ordinary g-order one-vector bubble vanishes before its radial integral,
including external hat momentum.  The complete low-order source/partner
census then excludes the potentially dangerous rank-three two-vector pole
by the exact ordinary gauge Ward identity.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import sympy as sp

from chiral_mixed_source_matching import ACTION, basis, graphs
from chiral_open_selfenergy import hats
import two_loop_primitive as ORIGINAL


def census(source, coupling, outputs, rigid_limit=1):
    """The present g-order source only needs one cubic action vertex."""
    rows = []
    for name, fields, order, rigid in ACTION:
        if order != coupling:
            continue
        for mixing in (0, 1):
            if rigid + mixing > rigid_limit:
                continue
            vertices = [source, fields] + ([("cb", "L")] if mixing else [])
            count = Counter()
            for slots, external, lines in graphs(vertices, outputs):
                count[",".join(sorted(slots[slot] for slot in external))] += 1
            rows.append({"vertex": name, "rigid_mixing": bool(mixing),
                         "rigid_ghost_degree": rigid + mixing,
                         "one_particle_irreducible_outputs": dict(sorted(count.items()))})
    return rows


def certificate():
    checks = {}

    def check(name, value):
        checks[name] = bool(value)
        assert value, name

    x, covariance = sp.symbols("Feynman_parameter Gaussian_covariance")
    scalar_gamma = []
    for number_hat in (1, 3):
        auxiliary = hats(number_hat)
        size = auxiliary[0].rows
        gamma = [sp.kronecker_product(g, sp.eye(size)) for g in ORIGINAL.cv.GAMMA]
        gamma += [sp.kronecker_product(ORIGINAL.cv.G5, g) for g in auxiliary]
        charge = sp.kronecker_product(ORIGINAL.cv.C4, sp.eye(size))
        inverse = charge.inv()
        full_size = charge.rows
        momentum = sp.symbols(f"p0:{len(gamma)}")
        slash = sum((p*g for p, g in zip(momentum, gamma)), sp.zeros(full_size))
        square = sum(p*p for p in momentum)
        state = sp.Matrix(sp.symbols(f"commuting_hat_spinor0:{size}"))
        rows = [sp.kronecker_product(sp.eye(4)[:, 2 + dotted], state)
                for dotted in (0, 1)]

        for mu, middle in enumerate(gamma):
            check(f"full_original_Majorana_vertex_symmetry_{number_hat}_{mu}",
                  charge*middle == (charge*middle).T)
            contracted = sum((g*middle*g for g in gamma), sp.zeros(full_size))
            check(f"formal_contracted_three_gamma_{number_hat}_{mu}",
                  contracted == (len(gamma)-2)*middle)
            repeated = (slash*middle*slash).applyfunc(sp.expand)
            check(f"same_external_momentum_three_blade_zero_{number_hat}_{mu}",
                  repeated == (square*middle-2*momentum[mu]*slash).applyfunc(sp.expand))
            averaged = covariance*contracted - x*(1-x)*repeated
            for first, second in product(range(2), repeat=2):
                literal = sp.expand((rows[first].T*averaged*inverse*rows[second])[0])
                check(f"all_open_momenta_all_source_dots_bubble_zero_{number_hat}_{mu}_{first}_{second}",
                      literal == 0)

        # The gauge-antifield/mixing triangle is the other actual 1PI
        # source family.  The mixing slash cancels its adjacent complete
        # propagator; no hat component or external antifield is closed.
        check(f"full_slash_square_before_mixing_{number_hat}",
              (slash*slash+square*sp.eye(full_size)).applyfunc(sp.expand) == sp.zeros(full_size))
        rigid = sp.kronecker_product(ORIGINAL.cv.XI4, state)
        for dotted, row in enumerate(rows):
            check(f"source_dotted_row_annihilates_original_rigid_spinor_{number_hat}_{dotted}",
                  sp.expand((row.T*rigid)[0]) == 0)

        # A nonzero rank-three numerator is deliberately retained.  Its
        # exact vanishing above follows from Gaussian averaging, not a
        # per-word trace or deletion of odd words.
        if number_hat == 3:
            first = gamma[4]
            middle = gamma[6]
            second = gamma[4]-gamma[5]
            negative = (rows[0].T*first*middle*second*inverse*rows[1])[0]
            check("unintegrated_three_hat_word_is_not_identically_zero", sp.expand(negative) != 0)
            scalar_gamma.append({"negative_control_full_polynomial": str(sp.expand(negative)),
                                 "loop_hat_direction": 0, "external_hat_direction": 1,
                                 "vector_hat_direction": 2})

    source_rows = census(("L", "L"), 1, 1)
    nonempty = [(row["vertex"], row["rigid_mixing"], row["one_particle_irreducible_outputs"])
                for row in source_rows if row["one_particle_irreducible_outputs"]]
    check("complete_source_g1_species_census",
          nonempty == [("gg", False, {"V": 2}),
                       ("L_antifield_gauge", True, {"AF_L": 2})])

    # Every free action-antifield vertex has at most one propagating
    # field and cannot lie on a 1PI loop.  Test all such original field
    # species without assuming a numerator zero.
    free_vertices = (("AF_V", "L"), ("AF_V", "c"), ("AF_L", "V"),
                     ("AF_L", "D"), ("AF_D", "L"), ("AF_cb", "B"))
    for free in free_vertices:
        for name, fields, order, rigid in ACTION:
            if order != 1:
                continue
            check("free_antifield_vertex_cannot_enter_source_ring_"+str((free, name)),
                  not list(graphs([("L", "L"), fields, free], 1)))

    # At rigid degree zero the classical coloured gauge partner is c*O,
    # with the original generator acting on either source colour.  Its
    # only g^2 ghost/vector graph is the just-proved zero ordinary bubble
    # with the source ghost external.
    partner_rows = census(("c", "L", "L"), 1, 2, rigid_limit=0)
    nonempty_partner = [(row["vertex"], row["one_particle_irreducible_outputs"])
                        for row in partner_rows if row["one_particle_irreducible_outputs"]]
    check("complete_coloured_gauge_partner_cV_census",
          nonempty_partner == [("gg", {"V,c": 2})])

    # Retain both dotted irreducible possibilities.  In particular the
    # rank-three hat tensor is kept by this dimension/spin census.
    local = {}
    for right_spin in (0, 1):
        full = basis(2, Fraction(3), Fraction(0), Fraction(right_spin), 0)
        rows = [row for row in full["allowed_families"] if row["rigid_ghost_degree"] == 0]
        local[str(right_spin)] = rows
        for number, row in enumerate(rows):
            fields = row["fields"]
            hat_indices = row["hatted_derivatives"] + sum("hat" in field for field in fields)
            if fields in (["lambda", "lambda"], ["lambdabar", "lambdabar"]):
                check(f"fermionic_counterterm_does_not_have_ghost_vector_variation_{right_spin}_{number}",
                      row["barred_derivatives"] == row["hatted_derivatives"] == 0)
            elif fields == ["Vhat", "Vhat"]:
                check(f"genuine_rank_three_source_candidate_is_retained_{right_spin}_{number}",
                      right_spin == 0 and hat_indices == 3 and row["barred_derivatives"] == 0)
            else:
                check(f"all_other_bosonic_ghost_nonminimal_AF_candidates_have_one_hat_index_{right_spin}_{number}",
                      hat_indices == 1)
    check("complete_rigid_zero_source_family_counts", [len(local[str(r)]) for r in (0, 1)] == [12, 3])

    # Exact coefficient proof of transversality: a degree-one three-form
    # vector kernel is B_mnr*(a*p_r+b*q_r).  The two independent Ward
    # contractions force both coefficients to zero, before any colour
    # relation.  The Levi-Civita array here is only one coefficient of an
    # arbitrary nonzero antisymmetric hat-state tensor.
    a, b = sp.symbols("first_momentum_coefficient second_momentum_coefficient")
    p, q = sp.symbols("ward_p0:3"), sp.symbols("ward_q0:3")
    kernel = sp.Matrix(3, 3, lambda m, n: sum(
        sp.LeviCivita(m, n, r)*(a*p[r]+b*q[r]) for r in range(3)))
    first_ward = (sp.Matrix([p])*kernel).applyfunc(sp.expand)
    second_ward = (kernel*sp.Matrix(q)).applyfunc(sp.expand)
    equations = []
    for value in list(first_ward)+list(second_ward):
        equations.extend(sp.Poly(value, *p, *q).coeffs())
    check("both_independent_full_hat_Ward_contractions_force_zero",
          sp.solve(equations, (a, b), dict=True) == [{a: 0, b: 0}])
    check("rank_three_candidate_is_nonzero_before_Ward_identity", kernel != sp.zeros(3))

    return {
        "scope": "Ordinary one-loop barlambda_dot_a^A barlambda_dot_b^B source normalization only, with full external hat momenta; no new two-loop physical coefficient",
        "all_open_g1_one_vector_amplitude": "zero before the Feynman-parameter or radial integrations, for both source dotted indices and every barred/hatted vector index",
        "exact_shifted_numerator": "Gaussian_covariance*(d-2)*gamma_M - x*(1-x)*(p^2*gamma_M-2*p_M*slash(p))",
        "rank_three_explanation": "The antisymmetric three-gamma part has two equal external momenta after the full Gaussian mean, and its covariance contraction is zero by antisymmetry",
        "complete_g1_source_census": source_rows,
        "complete_g2_coloured_gauge_partner_census": partner_rows,
        "rigid_zero_g2_local_source_families": local,
        "potential_rank_three_two_hat_vector_pole": "zero by the complete ordinary gauge source Ward identity: lower one-vector and ghost/vector partner poles are zero; every relevant antifield/nonminimal alternative has a vanishing rank-one constant-state factor",
        "gauge_identity_assumption": "The original pure-SYM ordinary gauge BRST identity is maintained exactly in dimensional regularization, including the full coloured source partner; no gauge trace is imposed",
        "negative_controls": scalar_gamma,
        "retained_ordinary_fermion_source_poles": "This packet does not compute the possible two-fermion g^2 counterterms or the rigid-degree-one g^2 antifield terms",
        "not_claimed": ["a vanishing full fbarlambda2 or barlambda3 Q2 channel", "a value or continuation for higher constant-spinor contraction invariants", "a complete higher-coupling source/partner normalization"],
        "all_checks_pass": True, "check_count": len(checks), "checks": checks,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    options = parser.parse_args()
    data = certificate()
    content = json.dumps(data, indent=2, sort_keys=True)+"\n"
    path = Path(__file__).with_suffix(".json")
    if options.check:
        assert path.read_text() == content
    else:
        path.write_text(content)
    print(json.dumps({"all_checks_pass": True, "check_count": data["check_count"]}))
