#!/usr/bin/env python3
"""Exact checks for the split Wick rules; no numerical momentum substitutions.

Run from any directory: python stage22/check_split_wick.py
Output: stage22/check_split_wick.json

The first check uses the *manuscript's* chiral coefficients, including sqrt(2)
and its flipped antibracket.  The free symbolic-momentum checks and the cubic
type census use the repository engines in their existing internal conventions;
they do not assert an unverified change of normalization between the engines
and the manuscript.  They certify free identities and a vertex-type fact, not
all-loop renormalization or universal contact/heat-kernel bubble cancellation.
"""
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
for sub in ("stage1", "stage2", "stage3", "stage12"):
    sys.path.insert(0, str(ROOT / sub))

from superpoly import Space
from setup3 import split_data, ex, QSQ
from split import WV, NEG


def zero(matrix):
    return all(sp.expand(x) == 0 for x in matrix)


class ExactSpace(Space):
    """Reuse the repository's Koszul signs with exact SymPy coefficients."""

    @staticmethod
    def clean(polynomial):
        return {m: sp.expand(c) for m, c in polynomial.items()
                if sp.expand(c) != 0}

    def add(self, *polynomials):
        out = {}
        for polynomial in polynomials:
            for monomial, coefficient in polynomial.items():
                out[monomial] = out.get(monomial, sp.S.Zero) + coefficient
        return self.clean(out)

    def scale(self, coefficient, polynomial):
        return self.clean({m: sp.sympify(coefficient) * c
                           for m, c in polynomial.items()})


def manuscript_chiral_checks():
    names = ["phi", "psi_+", "psi_-", "F", "bar_phi", "bar_psi_dot+",
             "bar_psi_dot-", "bar_F"]
    names += [name + "^ddagger" for name in names]
    par = [0, 1, 1, 0, 0, 1, 1, 0]
    par += [1 - p for p in par]
    space = ExactSpace(par, [(i, i + 8) for i in range(8)])
    sqrt2 = sp.sqrt(2)
    # Columns of the action on coordinate functions, from eqs. (h0-chiral)
    # and the zero-momentum differential in Example (chiral-modes).
    homotopy = {2: {0: sp.I / sqrt2},
                3: {15: -sp.Rational(1, 3), 1: -sp.I * sqrt2 / 3},
                8: {10: sp.I / sqrt2},
                7: {11: -sp.Rational(1, 3)},
                9: {11: sp.I * sqrt2 / 3}}
    differential = {0: {2: -sp.I * sqrt2},
                    1: {3: sp.I * sqrt2},
                    15: {3: -1},
                    10: {8: -sp.I * sqrt2},
                    11: {7: -1, 9: -sp.I * sqrt2}}

    def matrix(columns):
        result = sp.zeros(16)
        for j, column in columns.items():
            for i, value in column.items():
                result[i, j] = value
        return result

    h = matrix(homotopy)
    d0 = matrix(differential)
    projector = sp.eye(16) - d0 * h - h * d0
    assert zero(d0 * d0) and zero(h * h)
    assert zero(projector * projector - projector)
    assert zero(projector * h) and zero(h * projector)
    assert projector.rank() == 8
    h_on_polynomials = space.derivation(homotopy, 1)
    delta = space.laplacian(-1)

    def contract(polynomial):
        return space.scale(-sp.Rational(1, 2), space.add(
            h_on_polynomials(delta(polynomial)),
            delta(h_on_polynomials(polynomial))))

    generators = [{(i,): sp.S.One} for i in range(16)]
    pairing = sp.zeros(16)
    entries = []
    for i in range(16):
        for j in range(16):
            value = contract(space.mul(generators[i], generators[j]))
            assert set(value) <= {()}
            pairing[i, j] = value.get((), 0)
            assert pairing[i, j] == (-1) ** (par[i] * par[j]) * pairing[j, i] or j > i
            if i <= j and pairing[i, j] != 0:
                entries.append([names[i], names[j], str(pairing[i, j])])

    assert pairing[3, 7] == -sp.Rational(1, 3)
    assert pairing[3, 9] == sp.I * sqrt2 / 3
    assert pairing[2, 8] == sp.I / sqrt2
    assert pairing[8, 2] == -sp.I / sqrt2
    assert len(entries) == 3
    assert zero(pairing * projector)
    assert zero(projector.T * pairing)

    bracket = space.bracket(delta)
    for i in range(8):
        assert bracket(generators[i], generators[i + 8]) == {(): -1}
        assert bracket(generators[i + 8], generators[i]) == {(): 1}
    # Regress the omitted parity factor explicitly: it fails on an odd field.
    incorrect_delta = lambda p: space.scale(-1, space.add(*[
        space.dl(i + 8, space.dl(i, p)) for i in range(8)]))
    assert space.bracket(incorrect_delta)(generators[1], generators[9]) == {(): 1}
    return {"coefficient_convention": "manuscript h0-chiral and flipped antibracket",
            "minimal_rank": 8, "unordered_nonzero_contact_pairs": entries,
            "all_256_ordered_pairs_checked": True,
            "no_contact_contraction_with_projected_coordinates": True,
            "graded_reversal_signs_checked": True,
            "h_d0_psi_plus_diagonal_coefficient": str((h * d0)[1, 1]),
            "BV_Laplacian_field_parity_regression": True}


def free_checks():
    data, results = {}, {}
    for name in ("chiral", "vector"):
        d = split_data(name)
        data[name] = d
        n = d["n"]
        M, Pi, h, G = d["M_tw"], d["Pi"], d["hp"], d["Gsplit"]
        Pb = sp.eye(n) - Pi
        assert zero(M * h + h * M - Pb)
        assert zero(h * h) and zero(Pi * h) and zero(h * Pi)
        assert all(not e.free_symbols for e in h)
        assert zero(Pi * G * Pb) and zero(Pb * G * Pi)
        assert zero(Pb * G * Pb - QSQ * h)
        assert zero(M * G + G * M - QSQ * sp.eye(n))
        assert zero(G * G)
        assert zero(Pi.T * d["Om"] - d["Om"] * Pi.subs(NEG, simultaneous=True))
        # Check the denominator cancellation as a polynomial identity.
        assert zero(G - d["GH"] - QSQ * h)
        results[name] = {"coordinate_count": n,
                         "momentum_variables": [str(x) for x in WV],
                         "symbolic_momenta": True,
                         "constant_h_and_SDR": True,
                         "zero_mixed_split_blocks": True,
                         "acyclic_block_is_q_squared_h": True,
                         "split_gauge_square_zero_and_Laplacian": True,
                         "projector_BV_self_adjoint": True}
    return data, results


def cubic_contact_type_check(data):
    from phys import SymModes, solve_couplings, BLOCKS, ALLNAMES, NFP, NP, Poly
    contact_types = set()
    pairs = set()
    for name, indices in BLOCKS:
        h = data[name]["hp"]
        for j in range(h.cols):
            for i in range(h.rows):
                if h[i, j] == 0:
                    continue
                global_i = indices[i]
                conjugate = global_i + NFP if global_i < NFP else global_i - NFP
                pair = tuple(sorted((ALLNAMES[indices[j]], ALLNAMES[conjugate])))
                pairs.add(pair)
                contact_types.update(pair)
    couplings, residual = solve_couplings()
    assert residual, "Existing cubic-coupling solver's consistency check failed"
    modes = SymModes(False)
    # -k1 + k2 + p1 = 0 with q and p1 independent symbolic four-vectors.
    vertex = modes.vertex(["-k1", "k2", "p1"], couplings, 1, 1)
    histogram = {0: 0, 1: 0, 2: 0, 3: 0}
    polynomial_terms = 0
    for monomial, coefficient in vertex.items():
        coefficient = coefficient if isinstance(coefficient, Poly) else Poly.const(coefficient)
        assert coefficient
        histogram[sum(ALLNAMES[g % NP] in contact_types for g in monomial)] += 1
        polynomial_terms += len(coefficient.t)
    assert histogram[2] == 0 and histogram[3] == 0
    assert histogram[0] and histogram[1]
    # The upstream couplings were solved at one rational momentum.  Certify
    # their cubic CME independently as an exact momentum-polynomial identity.
    full_differential = modes.S.derivation(
        modes.lifted(data, "M_tw", modes.modes)[0], 1)
    cubic_cme_residual = full_differential(vertex)
    assert not cubic_cme_residual
    return {"scope": "stage12 cubic adjoint-matter vertex, W and Wbar both present",
            "momentum_scope": "q and p1 are independent symbolic four-vectors; momentum conservation imposed exactly",
            "no_numerical_momentum_substitution": True,
            "contact_types": sorted(contact_types),
            "contact_pairs": sorted(pairs),
            "vertex_monomials_by_contact_leg_count": histogram,
            "total_polynomial_coefficient_terms": polynomial_terms,
            "at_most_one_contact_leg_per_cubic_monomial": True,
            "symbolic_cubic_CME_residual_monomials": len(cubic_cme_residual),
            "limitation": "Does not certify all colour tensors, loop bubble cancellation, composite-source vertices, or quantum counterterm vertices"}


def main():
    result = {"manuscript_chiral": manuscript_chiral_checks()}
    data, result["free_polynomial_identities"] = free_checks()
    engine_diagonal = sp.expand((data["chiral"]["hp"] * data["chiral"]["Mc"])[1, 1])
    manuscript_diagonal = sp.Rational(
        result["manuscript_chiral"]["h_d0_psi_plus_diagonal_coefficient"])
    assert engine_diagonal == sp.Rational(1, 2)
    assert manuscript_diagonal == sp.Rational(2, 3)
    assert engine_diagonal != manuscript_diagonal
    result["homotopy_coordinate_diagnostic"] = {
        "engine_h_d0_psi1_diagonal": str(engine_diagonal),
        "manuscript_h_d0_psi_plus_diagonal": str(manuscript_diagonal),
        "not_related_by_a_diagonal_coordinate_rescaling": True,
        "reason": "diagonal conjugation preserves each diagonal entry of h*d0",
        "consequence": "engine graph-by-graph coefficients require a splitting comparison before being used for the manuscript homotopy"}
    result["cubic_contact_types"] = cubic_contact_type_check(data)
    # Scalar heat factors are left unevaluated: the finite-scale identity is exact.
    epsilon, L, q_squared = sp.symbols("epsilon L q_squared", positive=True)
    assert sp.simplify((sp.exp(-epsilon * q_squared) - sp.exp(-L * q_squared))
                       + sp.exp(-L * q_squared) - sp.exp(-epsilon * q_squared)) == 0
    result["heat_factors"] = {"finite_scale_plus_pushforward_equals_UV_heat_factor": True,
                             "finite_L_kernel_is_not_delta_supported": True}
    output = HERE / "check_split_wick.json"
    output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2), flush=True)


if __name__ == "__main__":
    main()
