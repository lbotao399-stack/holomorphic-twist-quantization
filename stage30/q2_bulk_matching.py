#!/usr/bin/env python3
"""Original finite bulk matching in f barlambda^2 and barlambda^3.

This is a new channel-specific graph census and complete-spinor tensor
calculation.  It retains split kinetic tensors, both breaking placements,
the cubic three-Majorana breaking, and source-antifield brackets.
No numerical two-loop amplitude is assumed by this certificate.
"""
from __future__ import annotations

import argparse
from collections import Counter
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage28"))
sys.path.insert(0, str(ROOT / "stage25"))
import conventions as CV
from chiral_open_selfenergy import hats
from chiral_mixed_source_matching import graphs
from two_loop_primitive import TRANSFORM_SYMPY


def sparse(matrix):
    return {"shape": list(matrix.shape), "unlisted_entries": "0",
            "entries": [[i, j, str(sp.expand(matrix[i, j]))]
                        for i, j in product(range(matrix.rows), range(matrix.cols))
                        if sp.expand(matrix[i, j]) != 0]}


def census(vertices, output):
    result = Counter()
    for fields, external, lines in graphs(vertices, len(output), loops=1):
        if sorted(fields[slot] for slot in external) != sorted(output):
            continue
        for ordered in permutations(external):
            if tuple(fields[slot] for slot in ordered) == tuple(output):
                result[ordered] += 1
    return [{"external_locations": key, "attachments": value}
            for key, value in sorted(result.items())]


def certificate():
    checks, records, tensors = {}, [], []

    def check(name, truth):
        checks[name] = bool(truth)
        assert truth, name

    def zero(name, matrix):
        value = matrix.applyfunc(sp.expand)
        check(name, value == sp.zeros(value.rows, value.cols))

    def count(name, vertices, output):
        rows = census(vertices, output)
        records.append({"family": name, "vertices": vertices,
                        "output": output, "attachments": rows,
                        "total": sum(row["attachments"] for row in rows)})
        return rows

    quadratic = {"LL": ("L", "L"), "VV": ("V", "V"),
                 "ghost": ("cb", "c"), "DD": ("D", "D")}
    cubic = {"LLV": ("L", "V", "L"), "VVV": ("V", "V", "V"),
             "ghostV": ("cb", "V", "c")}
    # The only direct evanescent source is E_f barlambda barlambda.
    for qname, qfields in quadratic.items():
        for cname, cfields in cubic.items():
            rows = count("fbarlambda2_E_action_" + qname + "_" + cname,
                         [("L", "L", "L"), qfields, cfields], ("L", "V"))
            check("E_kinetic_species_" + qname + "_" + cname,
                  bool(rows) == (qname == "LL" and cname == "LLV"))
            if rows:
                check("E_kinetic_source_fermion_external",
                      all(row["external_locations"][0][0] == 0 for row in rows))
    for name, fields in cubic.items():
        rows = count("fbarlambda2_E_vertex_" + name,
                     [("L", "L", "L"), fields], ("L", "V"))
        check("E_vertex_species_" + name, bool(rows) == (name == "LLV"))
    for name, fields in quadratic.items():
        rows = count("fbarlambda2_E_nonlinear_" + name,
                     [("V", "L", "L", "L"), fields], ("L", "V"))
        check("E_nonlinear_species_" + name, bool(rows) == (name == "LL"))
        if rows:
            check("E_nonlinear_hat_vector_is_external",
                  all(row["external_locations"][1] == (0, 0) for row in rows))

    for source, fields, output in (("fbarlambda2", ("V", "L", "L"), ("L", "V")),
                                   ("barlambda3", ("L", "L", "L"), ("L", "L"))):
        for name, pair in quadratic.items():
            rows = count(source + "_Delta0_action_" + name,
                         [fields, ("L", "L", "L"), pair], output)
            check(source + "_Delta0_kinetic_species_" + name,
                  bool(rows) == (name == "LL"))
        for bname, breaking in (("VL", ("V", "L")), ("DL", ("D", "L"))):
            for cname, vertex in cubic.items():
                rows = count(source + "_Delta_ct_quadratic_" + bname + "_" + cname,
                             [fields, breaking, vertex], output)
                check(source + "_Delta_quadratic_species_" + bname + "_" + cname,
                      bool(rows) == (bname == "VL" and
                         (cname == "LLV" or source == "fbarlambda2" and cname == "VVV")))
        for name, breaking in (("VVL", ("V", "V", "L")),
                              ("DVL", ("D", "V", "L")),
                              ("LLL", ("L", "L", "L")),
                              ("ghost_pair_L", ("cb", "c", "L"))):
            rows = count(source + "_Delta_ct_cubic_" + name, [fields, breaking], output)
            check(source + "_Delta_cubic_species_" + name,
                  bool(rows) == (name == "LLL" or source == "fbarlambda2" and name == "VVL"))
    for name, breaking in (("VL", ("V", "L")), ("DL", ("D", "L"))):
        rows = count("fbarlambda2_nonlinear_Delta_ct_" + name,
                     [("V", "V", "L", "L"), breaking], ("L", "V"))
        check("nonlinear_f_Delta_species_" + name, bool(rows) == (name == "VL"))

    # Direct source-antifield bracket has the same E_f barlambda pair
    # with an initial barred/hatted kinetic slash.  Its nonlinear piece
    # is an original one-propagator source tadpole.
    count("direct_completed_f_kinetic_bracket", [("L", "L", "L"), cubic["LLV"]], ("L", "V"))
    count("direct_completed_f_interaction_bracket", [("V", "L", "L", "L")], ("L", "V"))
    for source, output in ((("c", "V", "L", "L"), ("L", "V")),
                           (("c", "L", "L", "L"), ("L", "L"))):
        rows = count("direct_gauge_bracket_" + "".join(source), [source, ("cb", "L")], output)
        check("direct_gauge_rigid_mixing_graph_retained_" + "".join(source), bool(rows))

    bar_k = sp.Matrix(sp.symbols("bar_k0:4"))
    bar_q = sp.Matrix(sp.symbols("bar_q0:4"))
    bar_p = sp.Matrix(sp.symbols("bar_p0:4"))
    H = lambda vector: TRANSFORM_SYMPY * vector
    zero("original_curvature_null_transform", TRANSFORM_SYMPY.T * TRANSFORM_SYMPY)
    check("original_curvature_transverse", sp.expand(bar_k.dot(H(bar_k))) == 0)
    # A symbolic commuting endpoint tests the actual transpose identities,
    # rather than a selected constant-spinor component.
    for hat_count in (1, 3):
        hs = hats(hat_count)
        size = hs[0].rows
        dimension = 4 * size
        unit = sp.eye(dimension)
        gamma = [sp.kronecker_product(g, sp.eye(size)) for g in CV.GAMMA]
        gamma += [sp.kronecker_product(CV.G5, g) for g in hs]
        charge = sp.kronecker_product(CV.C4, sp.eye(size))
        inverse = charge.inv()
        chiral = sp.kronecker_product(CV.G5, sp.eye(size))
        w = sp.Matrix(sp.symbols("state0:" + str(size)))
        kh = sp.Matrix(sp.symbols("hat_k0:" + str(hat_count)))
        empty = sp.zeros(dimension)
        slash = lambda vector: sum((gamma[mu] * vector[mu] for mu in range(4)), empty)
        hat = sum((gamma[4 + mu] * kh[mu] for mu in range(hat_count)), empty)
        full_k, full_q = slash(bar_k) + hat, slash(bar_q) + hat
        source_row = sp.kronecker_product(CV.C4[CV.L_MINUS, :], w.T)
        xi_row = sp.kronecker_product(CV.XI4.T * CV.C4, w.T)
        endpoints = sp.Matrix.hstack(*(sp.kronecker_product(sp.eye(4)[:, 2 + a], w) for a in range(2)))
        inversion = {v: -v for v in kh}
        even = lambda matrix: ((matrix + matrix.subs(inversion, simultaneous=True)) / 2).applyfunc(sp.expand)
        zero("source_chirality_" + str(hat_count), source_row * chiral - source_row)
        zero("Xi_chirality_" + str(hat_count), xi_row * chiral - xi_row)
        zero("rigid_mixing_full_inverse_prop_cancel_" + str(hat_count),
             xi_row * full_k * full_k * inverse * endpoints)
        zero("rigid_mixing_after_exact_slash_cancellation_" + str(hat_count),
             xi_row * inverse * endpoints)
        for mu, gm in enumerate(hs):
            zero(f"rank_one_transpose_{hat_count}_{mu}", gm + gm.T)
            check(f"rank_one_arbitrary_commuting_state_{hat_count}_{mu}", sp.expand((w.T * gm * w)[0]) == 0)
        for mu, nu in product(range(hat_count), repeat=2):
            blade = (hs[mu] * hs[nu] - hs[nu] * hs[mu]) / 2
            zero(f"rank_two_transpose_{hat_count}_{mu}_{nu}", blade + blade.T)
        if hat_count == 3:
            check("rank_three_not_assumed_zero", sp.expand((w.T * hs[0] * hs[1] * hs[2] * w)[0]) != 0)

        # Ordinary E and direct finite completed-source brackets.
        for mu in range(4):
            for label, initial in (("bar", slash(bar_k)), ("hat", hat), ("hat_axial", hat * chiral)):
                zero(f"direct_completed_f_even_{hat_count}_{label}_{mu}",
                     even(source_row * initial * full_k * gamma[mu] * full_q * inverse * endpoints))
            for label, kinetic in (("bar", slash(bar_k)), ("hat", hat), ("hat_axial", hat * chiral)):
                zero(f"E_kinetic_insertion_even_{hat_count}_{label}_{mu}",
                     even(source_row * hat * full_k * kinetic * full_k * gamma[mu] * full_q * inverse * endpoints))
            for label, axial in (("vector", unit), ("axial", chiral)):
                zero(f"E_cubic_insertion_even_{hat_count}_{label}_{mu}",
                     even(source_row * hat * full_k * gamma[mu] * axial * full_q * inverse * endpoints))
        # A polynomial odd in the full hatted loop vector integrates to
        # zero. The scalar denominator is even at barred external momenta.
        odd_example = (source_row * hat * full_k * gamma[0] * full_q * inverse * endpoints).applyfunc(sp.expand)
        tensors.append({"hat_dimension": hat_count, "retained_E_bubble_before_hat_parity": sparse(odd_example)})

        # Complete quadratic breaking with one free vector. The split
        # form permits independent scalar coefficients in both blocks.
        for mu in range(4 + hat_count):
            coordinate = bar_k[mu] if mu < 4 else kh[mu - 4]
            basis = (
                gamma[mu] * bar_k.dot(bar_k), gamma[mu] * kh.dot(kh),
                coordinate * slash(bar_k), coordinate * hat,
                gamma[mu] * slash(bar_k) * hat,
                gamma[mu] * sp.Symbol("auxiliary_mass_squared"),
            )
            for index, value in enumerate(basis):
                zero(f"quadratic_breaking_split_chain_{hat_count}_{mu}_{index}",
                     xi_row * value * full_q * inverse * endpoints)
        hk = H(bar_k)
        hslash = slash(hk)
        for index, value in enumerate((hslash * bar_k.dot(bar_k), hslash * kh.dot(kh),
                                      hslash * slash(bar_k) * hat, hslash)):
            for mu in range(4):
                zero(f"quadratic_breaking_single_chain_even_{hat_count}_{index}_{mu}",
                     even(xi_row * value * full_k * gamma[mu] * full_q * inverse * endpoints))

        # Cubic VV Lambda breaking with one original field-strength leg.
        for nu in range(4):
            enu = sp.eye(4)[:, nu]
            def blade3(a, b, c):
                return (slash(a) * slash(b) * slash(c) + a.dot(b) * slash(c)
                        - a.dot(c) * slash(b) + b.dot(c) * slash(a))
            cubic_basis = (
                hslash * bar_k[nu], hslash * bar_p[nu],
                gamma[nu] * hk.dot(bar_k), gamma[nu] * hk.dot(bar_p),
                hk[nu] * slash(bar_k), hk[nu] * slash(bar_p),
                blade3(hk, enu, bar_k), blade3(hk, enu, bar_p),
                hk[nu] * hat, (hslash * gamma[nu] + hk[nu] * unit) * hat,
            )
            for index, value in enumerate(cubic_basis):
                zero(f"cubic_breaking_even_{hat_count}_{nu}_{index}",
                     even(xi_row * value * full_q * inverse * endpoints))

        # Every placement of the three-Majorana breaking reduces either
        # to the first (split) row or the internal barred-pair bubble.
        for mu in range(4 + hat_count):
            for label, axial in (("vector", unit), ("axial", chiral)):
                zero(f"cubic_Majorana_split_chain_{hat_count}_{mu}_{label}",
                     xi_row * gamma[mu] * axial * full_k * inverse * endpoints)
                zero(f"cubic_Majorana_internal_pair_{hat_count}_{mu}_{label}",
                     endpoints.T * full_k * gamma[mu] * axial * full_q * inverse * endpoints)

        # Inserting a finite kinetic term changes a propagator to the
        # same barred/hatted slash class. These exact identities prevent
        # a hidden longer Clifford word in Delta0 plus a counterterm.
        zero(f"kinetic_bar_reduction_{hat_count}",
             full_k * slash(bar_k) * full_k
             - ((kh.dot(kh) - bar_k.dot(bar_k)) * slash(bar_k) - 2 * bar_k.dot(bar_k) * hat))
        zero(f"kinetic_hat_reduction_{hat_count}",
             full_k * hat * full_k
             - ((bar_k.dot(bar_k) - kh.dot(kh)) * hat - 2 * kh.dot(kh) * slash(bar_k)))
        zero(f"kinetic_hat_axial_reduction_{hat_count}",
             full_k * hat * chiral * full_k + (bar_k.dot(bar_k) + kh.dot(kh)) * hat * chiral)

        # Direct finite supersymmetry changes of an original barred
        # gaugino are zero before a remaining graph is formed.
        xi = sp.kronecker_product(CV.XI4, w)
        for mu, nu in product(range(4 + hat_count), repeat=2):
            sigma = (gamma[mu] * gamma[nu] - gamma[nu] * gamma[mu]) / 4
            zero(f"direct_barred_gaugino_curvature_{hat_count}_{mu}_{nu}", endpoints.T * sigma * xi)
        zero(f"direct_barred_gaugino_auxiliary_{hat_count}", endpoints.T * xi)

    result = {
        "scope": "finite ordinary bulk, direct completed-source bracket, and separate action-breaking counterterm remainders for f barlambda^2 -> Lambda V and barlambda^3 -> Lambda Lambda, g^3, mass-independent local coefficients",
        "original_fields_retained": True,
        "source_prescription": "zero independent homogeneous finite source/partner terms, original massless Feynman-gauge BMHV action",
        "finite_bulk_coefficients": "arbitrary regular split-rotation-covariant renormalizable coefficients in the stated class",
        "all_original_barred_spinor_entries": True,
        "constant_spinor_endpoint": "symbolic commuting endpoint; rank-three negative control retained",
        "original_species_census": records,
        "retained_nonzero_tensors": tensors,
        "result": "all evaluated remaining graphs vanish as complete meromorphic amplitudes",
        "not_claimed": ["general chiral matter graphs", "arbitrary higher-derivative sources", "all coupling orders", "full Q2 or Q3", "independent physical-current normalization"],
        "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks,
    }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = certificate()
    path = Path(__file__).with_suffix(".json")
    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.check:
        assert path.read_text() == text
    else:
        path.write_text(text)
    print(json.dumps({"check_count": result["check_count"], "all_checks_pass": result["all_checks_pass"],
                      "census_families": len(result["original_species_census"])}))
