#!/usr/bin/env python3
"""All original one-loop four-scalar Yukawa words and auxiliary loops.

The two vertex matrices H,A in the code are respectively W_ij and
bar W^ij in the fixed Majorana flavour basis.  They are never commuted.
The final artifact spells out the corresponding full field expression.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage25"))
import conventions as CV
sys.path.insert(0, str(HERE))
from chiral_quadratic import compatible, pairings


def cyclic(word):
    return min(word[j:] + word[:j] for j in range(len(word)))


def cubic_vertex_census(external):
    vertices = {
        "W_aux": ("F", "P", "P"),
        "Wbar_aux": ("Fb", "Pb", "Pb"),
        "W_fermion": ("P", "M", "M"),
        "Wbar_fermion": ("Pb", "M", "M"),
    }
    results = []
    for names in product(vertices, repeat=3):
        fields = {(i, j): f for i, name in enumerate(names)
                  for j, f in enumerate(vertices[name])}
        # Every vertex of a cubic one-loop 1PI three-point graph has two
        # internal legs and exactly one external leg.
        for positions in product(range(3), repeat=3):
            outside = [(i, positions[i]) for i in range(3)]
            if Counter(fields[x] for x in outside) != Counter(external):
                continue
            inside = [x for x in fields if x not in outside]
            for edges in pairings(inside, fields):
                vertex_edges = [tuple(sorted((a[0], b[0]))) for a, b in edges]
                if sorted(vertex_edges) != [(0, 1), (0, 2), (1, 2)]:
                    continue
                results.append({"vertices": list(names),
                                "external_slots": [list(x) for x in outside],
                                "edges": [[list(a), list(b)] for a, b in edges]})
    return results


def compute():
    checks = []

    def check(name, expression, expected=0):
        difference = sp.simplify(expression - expected)
        if difference != 0:
            raise AssertionError((name, difference))
        checks.append(name)

    epsilon, barred, hatted = sp.symbols("epsilon barred hatted")
    gamma_hat = sp.Matrix([[0, 1], [-1, 0]])
    full_gamma = barred * sp.kronecker_product(CV.GAMMA[0], sp.eye(2)) + hatted * sp.kronecker_product(CV.G5, gamma_hat)
    blocks = {
        "H": sp.kronecker_product((sp.eye(4) + CV.G5) / 2, sp.eye(2)),
        "A": -sp.kronecker_product((sp.eye(4) - CV.G5) / 2, sp.eye(2)),
    }
    denominator = (4 - 2 * epsilon) * (6 - 2 * epsilon)
    angular = {
        barred**4: 24 / denominator,
        barred**2 * hatted**2: -8 * epsilon / denominator,
        hatted**4: (-2 * epsilon) * (2 - 2 * epsilon) / denominator,
    }
    check("complete_rank_four_angular_partition",
          angular[barred**4] + 2 * angular[barred**2*hatted**2] + angular[hatted**4], 1)
    records = []
    cyclic_coefficients = defaultdict(lambda: sp.Integer(0))
    cyclic_poles = defaultdict(lambda: sp.Integer(0))
    for word_tuple in product("HA", repeat=4):
        word = "".join(word_tuple)
        matrix = sp.eye(8)
        for letter in word:
            matrix = matrix * full_gamma * blocks[letter]
        # Normalized hat trace gives the declared original trace(1)=4.
        numerator = sp.expand(sp.trace(matrix) / 2)
        averaged = sp.simplify(numerator.subs(angular, simultaneous=True))
        if word in ("HHHH", "AAAA"):
            target = 2*hatted**4
        elif word in ("HAHA", "AHAH"):
            target = 2*barred**4
        else:
            target = -2*barred**2*hatted**2
        check("original_box_word_" + word, numerator, target)
        check("word_cyclic_trace_" + word, numerator,
              sp.expand(sp.trace(full_gamma*blocks[word[1]]*full_gamma*blocks[word[2]]*
                                  full_gamma*blocks[word[3]]*full_gamma*blocks[word[0]])/2))
        pole = -sp.Rational(1, 8) * averaged.subs(epsilon, 0)
        finite = -sp.Rational(1, 8) * sp.diff(averaged, epsilon).subs(epsilon, 0)
        cyclic_coefficients[cyclic(word)] += finite
        cyclic_poles[cyclic(word)] += pole
        records.append({"word": word, "full_numerator": str(numerator),
                        "angular_coefficient": str(sp.factor(averaged)),
                        "pole": str(pole), "evanescent_finite": str(finite)})

    # Independent original off-shell boson Hessian: variables are
    # (phi,barphi,F,barF); all four blocks remain present.  The trace
    # expansion follows their actual propagators, including -1 for FbarF.
    H = sp.Matrix([[1, 2], [2, 3]])
    A = sp.Matrix([[-1, 1], [1, 2]])
    zero = sp.zeros(2)
    identity = sp.eye(2)
    k_squared = sp.Symbol("k_squared", nonzero=True)
    free_boson = sp.BlockMatrix([
        [zero, -k_squared*identity, zero, zero],
        [-k_squared*identity, zero, zero, zero],
        [zero, zero, zero, identity],
        [zero, zero, identity, zero],
    ]).as_explicit()
    interaction_boson = sp.BlockMatrix([
        [zero, zero, H, zero],
        [zero, zero, zero, A],
        [H, zero, zero, zero],
        [zero, A, zero, zero],
    ]).as_explicit()
    ratio = free_boson.inv()*interaction_boson
    # log Z_bos=-1/2 Tr log Hessian, so quartic coefficient is +1/8.
    check("original_auxiliary_hessian_quartic",
          sp.trace(ratio**4)/8, sp.trace(H*A*H*A)/(2*k_squared**2))
    check("original_auxiliary_hessian_quadratic",
          sp.trace(ratio**2)/4, -sp.trace(H*A)/k_squared)
    check("boson_auxiliary_propagator_sign", -free_boson.inv()[4, 6], -1)
    check("boson_scalar_propagator_sign", -free_boson.inv()[0, 2], 1/k_squared)
    cyclic_poles[cyclic("HAHA")] += sp.Rational(1, 2)
    check("all_non_evanescent_four_scalar_poles_cancel", sum(cyclic_poles.values()))
    for word, value in cyclic_poles.items():
        check("pole_colour_word_"+word, value)

    # Direct noncommuting-flavour Majorana Hessian expansion, independently
    # assembled as a single matrix, rather than summing precomputed words.
    action_mass = sp.kronecker_product(blocks["H"], H) + sp.kronecker_product(blocks["A"], A)
    free_inverse = sp.I*sp.kronecker_product(full_gamma, identity)
    direct_quartic_numerator = sp.expand(-sp.trace((free_inverse*action_mass)**4)/16)
    from_words = 0
    for record in records:
        flavour = identity
        for letter in record["word"]:
            flavour = flavour*(H if letter == "H" else A)
        from_words += -sp.Rational(1, 8)*sp.sympify(record["full_numerator"])*sp.trace(flavour)
    check("full_noncommuting_majorana_hessian", direct_quartic_numerator, from_words)

    # A separate exact determinant for one flavour resums the scalar
    # background masses.  The auxiliary Hessian stays uneliminated above;
    # this determinant identity is an additional algebraic check.
    m, mb = sp.symbols("m mb")
    single_mass = m*blocks["H"] + mb*blocks["A"]
    original_dirac = sp.I*full_gamma + single_mass
    expected_det = ((barred**2+hatted**2+m*mb)**2-hatted**2*(m+mb)**2)**2
    check("single_flavour_original_majorana_determinant",
          sp.factor(original_dirac.det()), expected_det)
    common_mass_squared = sp.Symbol("common_mass_squared", positive=True)
    # The n=1 and n=2 moments of the exact logarithm leave all finite
    # terms.  Rising(-epsilon,n) is from the complete hatted angular
    # tensor, not an assigned integer dimension.
    moment_one_finite = sp.limit((-epsilon)*sp.gamma(epsilon-1)*common_mass_squared**(1-epsilon), epsilon, 0)
    moment_two_finite = sp.limit((-epsilon)*(1-epsilon)*sp.gamma(epsilon)/6*common_mass_squared**(-epsilon), epsilon, 0)
    check("resummed_hat_moment_one", moment_one_finite, common_mass_squared)
    check("resummed_hat_moment_two", moment_two_finite, -sp.Rational(1, 6))
    for power in range(3, 7):
        check("ultraviolet_convergent_resummed_moment_"+str(power),
              sp.limit(sp.rf(-epsilon, power)*sp.gamma(power-2+epsilon)/sp.gamma(2*power), epsilon, 0))
    from_determinant = sp.expand(-m*mb*(m+mb)**2/2+(m+mb)**4/24)
    from_box_words = 0
    for word, coefficient in cyclic_coefficients.items():
        from_box_words += coefficient*m**word.count("H")*mb**word.count("A")
    check("independent_resummed_finite_potential", from_determinant, from_box_words)
    check("opposite_mass_control", from_determinant.subs(mb, -m))
    check("equal_mass_nonzero_control", from_determinant.subs(mb, m), -sp.Rational(4, 3)*m**4)

    # The ordinary auxiliary superpotential vertices themselves receive
    # no one-loop 1PI triangle.  This supplies a graph-level zero for the
    # homogeneous Fphi^2 normalization used by subsequent sewings.
    cubic = {}
    for auxiliary, scalar_pair in product(("F", "Fb"), (("P", "P"), ("P", "Pb"), ("Pb", "Pb"))):
        external = (auxiliary,) + scalar_pair
        name = "_".join(external)
        graphs = cubic_vertex_census(external)
        if graphs:
            raise AssertionError((name, graphs))
        checks.append("original_triangle_absence_"+name)
        cubic[name] = graphs

    return {
        "all_pass": True, "check_count": len(checks), "checks": checks,
        "scheme": "Original e^S massless cubic superpotential, complete off-shell scalar/auxiliary and Majorana Hessians, BMHV trace(1)=4.",
        "ordered_yukawa_words": records,
        "cyclic_finite_effective_action_coefficients_in_units_1_over_16pi2": {
            word: str(value) for word, value in sorted(cyclic_coefficients.items())},
        "finite_restoring_action": "Negative of the displayed finite effective-action coefficients; no independent homogeneous finite superpotential counterterm.",
        "scalar_auxiliary_quartic_coefficient": "+Tr(W''*barW''*W''*barW'')/2 times the logarithmic scalar integral",
        "single_flavour_resummed_difference": "1/2 integral log(1-hat(k)^2*(m+bar_m)^2/(k^2+m*bar_m)^2)",
        "single_flavour_finite": str(from_determinant),
        "cubic_original_graphs": cubic,
        "not_claimed": ["Gauge-dependent and mixed gauge-Yukawa restoration", "Massive or linear-superpotential expansion", "Composite-source normalization or Q1-Q3 completion"],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = compute()
    path = HERE / "chiral_quartic.json"
    if args.check:
        if result != json.loads(path.read_text()):
            raise AssertionError("Fresh original Hessian/word computation differs from certificate")
    else:
        path.write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
    print(json.dumps({"all_pass": True, "check_count": result["check_count"],
                      "ordered_yukawa_words": len(result["ordered_yukawa_words"])}))


if __name__ == "__main__":
    main()
