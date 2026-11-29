#!/usr/bin/env python3
"""Literal-action certificate for chiral-superpotential independence.

Run from any directory: python stage26/superpotential_charge.py
No action coefficient is fitted.  No external field is discarded in the
Wick or doublet checks.  All momentum components remain formal variables.
The all-order and arbitrary-representation argument is in
superpotential_proof.md; finite tests below are not its substitute.
"""
from collections import Counter
from fractions import Fraction
import hashlib
import itertools
import json
from pathlib import Path
import sys

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "stage23"), str(ROOT / "stage2")]
import manuscript_cubic as MC

Exact, NP, NF = MC.Exact, MC.NP, MC.NF
CHARGE = {12: 1, 14: 1, 32: -1, 34: -1}


def charge(monomial):
    return sum(CHARGE.get(g % NP, 0) for g in monomial)


def charged_number(monomial):
    return sum(g % NP in CHARGE for g in monomial)


def histogram(polynomial):
    return dict(sorted(Counter(charge(m) for m in polynomial).items()))


def main():
    result = {
        "baseline": "a586fcb6d13691c6ca4cf3a83b9c223182702398",
        "action": "literal manuscript, source-corrected connection and Yukawa signs",
        "coefficient_field": "Q(i,sqrt(2))[q_0,...,q_3,p_0,...,p_3,g,y,ybar]",
        "fitted_coefficients": False,
        "numerical_momentum_substitution": False,
        "external_field_restriction_in_Wick_checks": False,
        "checks": {},
    }
    checks = result["checks"]
    md = MC.Modes()
    S = md.S
    data = {kind: MC.free.data(kind) for kind, _ in MC.BLOCKS}
    q2 = sum(q * q for q in MC.free.Q)
    for values in data.values():
        values["GS"] = (values["GH"] + q2 * values["h"]).applyfunc(sp.expand)
    built = MC.build(md)
    triple = ["-k1", "k2", "p1"]
    opposite = ["k1", "-k2", "-p1"]
    vertices = MC.vertices(md, triple)
    right = MC.vertices(md, opposite)
    result["charges"] = {MC.NAMES[j]: value for j, value in CHARGE.items()}
    result["vertex_charge_histograms"] = {k: histogram(v) for k, v in vertices.items()}
    result["free_action_charge_histogram"] = histogram(built["free"])
    checks["all_477_cubic_monomials_nonnegative"] = (
        sum(map(len, vertices.values())) == 477
        and all(charge(m) >= 0 for v in vertices.values() for m in v)
    )
    checks["every_chiral_W_monomial_has_charge_two"] = (
        bool(vertices["W"]) and all(charge(m) == 2 for m in vertices["W"])
    )
    checks["every_antichiral_Wbar_monomial_has_charge_zero"] = (
        bool(vertices["Wbar"]) and all(charge(m) == 0 for m in vertices["Wbar"])
    )
    checks["quadratic_action_charges_zero_or_one"] = all(
        charge(m) in (0, 1) for m in built["free"]
    )
    result["neutral_cubic_charged_field_types"] = sorted({
        tuple(sorted(MC.NAMES[g % NP] for g in monomial))
        for vertex in vertices.values() for monomial in vertex
        if charge(monomial) == 0 and charged_number(monomial)
    })
    # Complete field-antifield pairing, not a reduced letter pairing.
    checks["all_40_BV_pairings_neutral"] = all(
        CHARGE.get(j, 0) + CHARGE.get(j + NF, 0) == 0 for j in range(NF)
    )
    edge = MC.edge_space(md, 1)
    result["line_checks"] = {}
    for key in ("heat", "h", "GH", "GS", "G0"):
        if key == "heat":
            operator = lambda p: S.scale(-1, edge.laplacian(1)(p))
        else:
            derivation = S.derivation(md.lifted(data, key, ["k1", "-k1"])[0], 1)
            operator = lambda p, d=derivation: MC.physical_propagator(md, edge, d, p)
        joined, charged, nonneutral = [], [], []
        for a, b in itertools.product(range(NP), repeat=2):
            product = S.mul({(md.idx["k1"] * NP + a,): Exact.const(1)},
                            {(md.idx["-k1"] * NP + b,): Exact.const(1)})
            value = S.clean(operator(product))
            if value:
                record = [MC.NAMES[a], MC.NAMES[b], str(value.get((), 0))]
                joined.append(record)
                if CHARGE.get(a, 0) or CHARGE.get(b, 0):
                    charged.append(record)
                if CHARGE.get(a, 0) + CHARGE.get(b, 0):
                    nonneutral.append(record + [CHARGE.get(a, 0) + CHARGE.get(b, 0)])
        result["line_checks"][key] = {
            "coordinate_pairs_examined": NP * NP,
            "nonzero_pairs": len(joined), "charged_pairs": charged,
            "nonneutral_pairs": nonneutral,
        }
        checks[key + "_line_neutral" if key != "G0" else "standard_gauge_negative_control"] = (
            not nonneutral if key != "G0" else bool(nonneutral)
        )
        print("line", key, len(joined), "nonneutral", len(nonneutral), flush=True)

    # Independent quadratic action versus all original 40 coordinate variations.
    full_columns, _ = md.lifted(data, "M", md.modes)
    D = S.derivation(full_columns, 1)
    free_residuals = []
    for j in range(NP):
        g = md.idx["k1"] * NP + j
        actual = S.scale(-1, MC.bracket(S, built["free"], {(g,): Exact.const(1)}))
        expected = {(i,): c for i, c in full_columns.get(g, {}).items()}
        if S.sub(actual, expected):
            free_residuals.append(MC.NAMES[j])
    result["quadratic_variation_residuals"] = free_residuals
    checks["all_40_quadratic_variations_match_literal_action"] = not free_residuals

    neutral_columns = {j: {i: c for i, c in col.items()
                           if CHARGE.get(i % NP, 0) == CHARGE.get(j % NP, 0)}
                       for j, col in full_columns.items()}
    positive_columns = {j: {i: c for i, c in col.items()
                            if CHARGE.get(i % NP, 0) > CHARGE.get(j % NP, 0)}
                        for j, col in full_columns.items()}
    checks["free_differential_never_decreases_charge"] = all(
        CHARGE.get(i % NP, 0) >= CHARGE.get(j % NP, 0)
        for j, col in full_columns.items() for i in col
    )
    Dzero, Dpositive = S.derivation(neutral_columns, 1), S.derivation(positive_columns, 1)
    rho_columns = {}
    for mode in md.modes:
        offset = md.idx[mode] * NP
        rho_columns[offset + 14] = {offset + 12: Exact.const(sp.I / sp.sqrt(2))}
        rho_columns[offset + 32] = {offset + 34: Exact.const(sp.I / sp.sqrt(2))}
    rho = S.derivation(rho_columns, 1)
    doublet_residuals = []
    result["neutral_differential_on_doublets"] = {}
    for j in range(NP):
        g = md.idx["k1"] * NP + j
        p = {(g,): Exact.const(1)}
        residual = S.sub(S.add(Dzero(rho(p)), rho(Dzero(p))),
                         S.scale(int(j in CHARGE), p))
        if residual:
            doublet_residuals.append(MC.NAMES[j])
        if j in CHARGE:
            result["neutral_differential_on_doublets"][MC.NAMES[j]] = [
                {"field": MC.NAMES[m[0] % NP], "coefficient": str(c)}
                for m, c in Dzero(p).items()
            ]
    checks["rho_anticommutator_is_charged_number_on_all_40_generators"] = not doublet_residuals
    result["doublet_residuals"] = doublet_residuals

    def H(polynomial):
        value = rho(polynomial)
        assert all(charged_number(m) for m in value)
        return {m: c * Exact.const(Fraction(1, charged_number(m))) for m, c in value.items()}

    def Hfull(polynomial):
        if not polynomial:
            return {}
        assert all(charge(m) > 0 for m in polynomial)
        out, term = {}, polynomial
        bound = 2 * max(map(len, polynomial)) + 1
        for _ in range(bound):
            local = H(term)
            out = S.add(out, local)
            term = S.scale(-1, Dpositive(local))
            if not term:
                return out
        raise AssertionError("charge-increasing local series did not terminate")

    # Exact finite replay of the general local homotopy identity.  Neutral
    # chiral coordinates are retained; derivatives are symbolic in M.
    local = MC.Space([MC.PARITY[j] for j in MC.BLOCKS[1][1]], [])
    tested, failures = 0, []
    for monomial in local.monomials(3):
        mono = tuple(MC.BLOCKS[1][1][j] for j in monomial)
        if charge(mono) <= 0:
            continue
        p = {mono: Exact.const(1)}
        residual = S.sub(S.add(D(Hfull(p)), Hfull(D(p))), p)
        tested += 1
        if residual:
            failures.append([MC.NAMES[g] for g in mono])
    result["full_free_local_homotopy"] = {"positive_charge_polynomials_through_degree_three": tested,
                                           "residuals": failures,
                                           "all_four_momentum_components_symbolic": True}
    checks["positive_charge_homotopy_replay"] = tested > 0 and not failures
    # Genuine normalization control: omitting i/sqrt(2) must fail.
    badrho = S.derivation({j: {i: Exact.const(1) for i in col}
                          for j, col in rho_columns.items()}, 1)
    p = {(12,): Exact.const(1)}
    bad = S.sub(S.add(Dzero(badrho(p)), badrho(Dzero(p))), p)
    result["homotopy_negative_control"] = {"residual": [str(c) for c in bad.values()]}
    checks["homotopy_normalization_negative_control_nonzero"] = bool(bad)

    # W = y tr(phi^3)/3, full source normalization; no inverse field map.
    primitive = MC.trace(S, (-MC.I * MC.SQRT2 * Exact.const(Fraction(1, 2)) * MC.W)
                         * (md.field(13) * md.field(12) * md.field(12)))
    primitive_residual = S.sub(D(primitive), built["W"])
    checks["literal_chiral_W_equals_free_BV_of_primitive"] = not primitive_residual
    checks["primitive_BV_Laplacian_zero"] = not S.laplacian(1)(primitive)
    checks["primitive_bracket_with_W_zero"] = not MC.bracket(S, primitive, built["W"])
    checks["primitive_bracket_with_Wbar_zero"] = not MC.bracket(S, primitive, built["Wbar"])
    checks["primitive_and_W_have_charge_two"] = all(charge(m) == 2 for m in primitive)
    # The gauge part of the full variation, evaluated from original matrix
    # products, including its odd Leibniz sign.  The proof generalizes it
    # to every invariant symmetric superpotential tensor.
    c, psi, phi = md.field(9), md.field(13), md.field(12)
    gauge_variation = MC.trace(S, -MC.GAUGE * MC.comm(c, psi) * phi * phi
                              + MC.GAUGE * psi * MC.comm(c, phi) * phi
                              + MC.GAUGE * psi * phi * MC.comm(c, phi))
    checks["full_gauge_variation_of_primitive_zero"] = not gauge_variation
    bad_gauge_variation = MC.trace(S, -MC.GAUGE * MC.comm(c, psi) * phi * phi
                                  - MC.GAUGE * psi * MC.comm(c, phi) * phi
                                  - MC.GAUGE * psi * phi * MC.comm(c, phi))
    checks["wrong_odd_Leibniz_sign_negative_control_nonzero"] = bool(bad_gauge_variation)
    result["primitive"] = {"formula": "(-i/sqrt(2)) psi_+^I partial_I W",
                           "reference_monomials": len(primitive),
                           "free_variation_residual_terms": len(primitive_residual),
                           "gauge_variation_residual_terms": len(gauge_variation),
                           "wrong_Leibniz_residual_terms": len(bad_gauge_variation)}
    # All original external fields remain in these marked bubbles.
    result["W_marked_bubbles"] = {}
    for placement in ("left", "right"):
        left_vertex = vertices["W"] if placement == "left" else S.add(*vertices.values())
        right_vertex = right["W"] if placement == "right" else S.add(*right.values())
        for marked, ordinary in ((1, 2), (2, 1)):
            heat = MC.physical_heat(md, MC.edge_space(md, marked), left_vertex, right_vertex)
            for key in ("h", "GH"):
                derivation = S.derivation(md.lifted(data, key,
                                                   [f"k{ordinary}", f"-k{ordinary}"])[0], 1)
                output = S.clean(MC.physical_propagator(md, MC.edge_space(md, ordinary), derivation, heat))
                name = f"W_{placement}_heat_{marked}_{key}"
                result["W_marked_bubbles"][name] = {"field_monomials": len(output),
                                                    "charge_histogram": histogram(output)}
                checks[name + "_charge_at_least_two"] = all(charge(m) >= 2 for m in output)
    # Representation-free field-type statements for off-shell quartics and
    # quadratic/cubic W, recorded separately from the literal cubic census.
    result["arbitrary_representation_field_types"] = {
        "gauge_quartic": {"type": "V V V V", "charge": 0},
        "matter_seagull": {"type": "bar_phi V V phi", "charge": 1},
        "W_quadratic_F_term": {"type": "F phi", "charge": 1},
        "W_quadratic_Yukawa": {"type": "psi_+ psi_-", "charge": 1},
        "W_cubic_F_term": {"type": "F phi phi", "charge": 2},
        "W_cubic_Yukawa": {"type": "psi_+ psi_- phi", "charge": 2},
        "Wbar_all_degrees": {"charge": 0},
    }
    result["source_scope"] = {
        "letters": ["c", "f_{++}", "bar_phi_I", "psi_+^I + i sqrt(2) bar_F^{ddagger I}"],
        "derivatives": "arbitrary finite D_{+dot a} jets and finite polynomials/products",
        "all_source_vertices_have_charge_zero": True,
        "negative_charge_source_vertices": "not covered by this selection theorem",
    }
    checks["BPS_letters_and_covariant_connection_all_charge_zero"] = all(
        CHARGE.get(j, 0) == 0 for j in (0, 1, 2, 3, 9, 13, 16, 25, 39)
    )
    result["input_sha256"] = {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                              for path in [ROOT / "stage23/manuscript_cubic.py",
                                           ROOT / "stage23/manuscript_free.py",
                                           ROOT / "stage22/homotopy-bridge-manuscript.py"]}
    result["check_count"] = len(checks)
    result["all_passed"] = all(checks.values())
    output_path = Path(__file__).with_suffix(".json")
    output_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"checks": len(checks), "all_passed": result["all_passed"],
                      "homotopy_polynomials": tested, "failed": [k for k, v in checks.items() if not v]}, indent=2))
    assert result["all_passed"], [k for k, v in checks.items() if not v]


if __name__ == "__main__":
    main()
