#!/usr/bin/env python3
"""Independent ordinary g-order generalized-source pole and normalization review.

The original matter/Yukawa tensors are evaluated directly.  The source
Jacobian endpoints stay open; no trace cyclicity or adjoint assumption is
used to calculate the bubble.
"""
from __future__ import annotations
import argparse
import itertools
import json
from pathlib import Path
import sympy as sp
import chiral_backend as C
from chiral_konishi import serialize

HERE = Path(__file__).resolve().parent


class SingleGeneratorRing(C.M.MatterRing):
    def __init__(self, word):
        super().__init__(C.E.Model, C.FirstJetEngine(1, 1))
        assert word in ("rho", "rho_transpose")
        self.word = word

    def colour(self, terms, lines, assignment, externals):
        names = {}
        for number, (left, right) in enumerate(lines):
            names[left] = names[right] = "edge_" + str(number)
        for slot, external in assignment.items():
            names[slot] = externals[external][2]
        matrices, source = [], None
        for vertex, term in enumerate(terms):
            local = {slot.col: names[vertex, position]
                     for position, slot in enumerate(term.slots)}
            for colour in term.colour:
                mapped = tuple(local.get(x, x) for x in colour[1:])
                if colour[0] == "source_derivative":
                    assert source is None
                    source = mapped
                else:
                    assert colour[0] == "T"
                    matrices.append(mapped)
        assert source is not None and len(matrices) == 1
        gauge, row, column = matrices[0]
        assert gauge == "A" and set(source) == {row, column}
        word = "rho" if source == (row, column) else "rho_transpose"
        return (C.E.QQ_I(1), word) if word == self.word else None


def bubble(component, word):
    source = C.source(component)
    source.terms[0].colour = [("source_derivative", "y", "x")]
    ring = SingleGeneratorRing(word)
    result = ring.run(source, [C.yukawa_bar()], [("L", 0, "A")], order=1)
    return serialize(result, (4,))


def exterior_product(left, right):
    """Two independent odd generators; canonical ordering retains their sign."""
    if left == right:
        return {}
    return {tuple(sorted((left, right))): 1 if left < right else -1}


def add_polynomial(target, source, multiplier):
    for key, value in source.items():
        target[key] = sp.expand(target.get(key, 0) + multiplier * value)
    for key in list(target):
        if target[key] == 0:
            del target[key]


def two_gauginos(first, second):
    result = {}
    for dotted, other in itertools.product(range(2), repeat=2):
        add_polynomial(result, exterior_product((first, dotted), (second, other)),
                       C.CV.EPS_UP[dotted, other])
    return result


def certificate():
    checks, rows = {}, []
    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name
    for component in (0, 1):
        for word in ("rho", "rho_transpose"):
            output = bubble(component, word)
            lookup = {tuple(entry["external_momentum_powers"]):
                      {tuple(value["index"]): value for value in entry["entries"]}
                      for entry in output}
            for mu, spinor in itertools.product(range(4), repeat=2):
                momentum = tuple(int(i == mu) for i in range(4))
                value = lookup.get(momentum, {}).get((spinor,), {})
                # This is the original antichiral Yukawa field content,
                # with every one of the four external entries retained.
                expected = (sp.I * C.CV.GAMMA[mu][component, spinor] / 2
                            if word == "rho" and spinor >= 2 else 0)
                check(f"complete_original_pole_{component}_{word}_{mu}_{spinor}",
                      sp.sympify(value.get("pole", "0")) == expected)
                check(f"finite_evanescent_tail_{component}_{word}_{mu}_{spinor}",
                      sp.sympify(value.get("finite", "0")) == 0)
                numerator = sp.sympify(value.get("numerator", "0"))
                n = sp.Symbol("n")
                check(f"exact_dimension_dependence_{component}_{word}_{mu}_{spinor}",
                      sp.expand(numerator - expected * (n + 4) * (n + 6)) == 0)
            rows.append({"source_component": component, "open_colour_word": word,
                         "complete_original_output": output})
    # The covariant divergence has Q variation F_ABC lambda_B lambda_C.
    # Its spinor-contracted product is symmetric in the two adjoint indices.
    for first, second in itertools.product(range(3), repeat=2):
        check(f"two_gaugino_colour_symmetry_{first}_{second}",
              two_gauginos(first, second) == two_gauginos(second, first))
    for external in range(3):
        result = {}
        for first, second in itertools.product(range(3), repeat=2):
            add_polynomial(result, two_gauginos(first, second),
                           sp.LeviCivita(external, first, second))
        check(f"ordinary_Q_covariant_divergence_zero_{external}", not result)

    # A concrete allowed finite source change at cubic scalar degree.
    fields = sp.Matrix(sp.symbols("barphi_1 barphi_2 barphi_3"))
    matrix = sp.zeros(3)
    for first, second in itertools.product(range(3), repeat=2):
        matrix[first, second] = sp.expand(-2 * sum(
            sp.LeviCivita(first, j, k) * sp.LeviCivita(j, second, l) *
            fields[k] * fields[l] for j, k, l in itertools.product(range(3), repeat=3)))
        expected = 2 * ((fields.dot(fields) if first == second else 0)
                        - fields[first] * fields[second])
        check(f"homogeneous_finite_source_changes_target_{first}_{second}",
              sp.expand(matrix[first, second] - expected) == 0)
    for generator, first, j, k in itertools.product(range(3), repeat=4):
        invariant = sum(
            sp.LeviCivita(generator, first, x) * sp.LeviCivita(x, j, k) +
            sp.LeviCivita(generator, j, x) * sp.LeviCivita(first, x, k) +
            sp.LeviCivita(generator, k, x) * sp.LeviCivita(first, j, x)
            for x in range(3))
        check(f"finite_source_gauge_invariant_{generator}_{first}_{j}_{k}",
              invariant == 0)
    check("finite_source_ambiguity_is_nonzero",
          matrix.subs({fields[0]: 0, fields[1]: 0}) ==
          sp.diag(2 * fields[2]**2, 2 * fields[2]**2, 0))
    check("finite_source_preserves_dimension",
          sp.Rational(1) + 2 + sp.Rational(3, 2) ==
          3 + sp.Rational(3, 2))
    return {
        "scope": "ordinary one-loop g-order source pole and normalization audit for generalized antichiral polynomial sources",
        "units": "sqrt(2)*g/(16*pi**2); pole includes 1/epsilon",
        "source_index_coefficient": "partial barh_i / partial barphi_j",
        "matrix_word_indices": "(rho_A)^i_j, with both source matter indices open",
        "ordinary_pole": "+i/2 times the original source row gamma^mu and antichiral Yukawa output times p_mu",
        "minimal_subtraction_counterterm_sign": "opposite to the displayed original pole",
        "finite_evanescent_internal_dimension_tail": "0",
        "ordinary_offshell_finite_bubble": "not assigned by a local pole calculation; its scalar massless bubble remains nonlocal",
        "complete_bubble_results": rows,
        "covariant_completion_Q": "Q[coefficient_A(barphi) D_{+dot a}barlambda^{A dot a}]=0 because Qbarphi=0 and the F contraction is antisymmetric",
        "homogeneous_finite_source_example": "hbar*g*F_Ajk*barphi^k*(D_{+dot a}barphi^j)*barlambda^{A dot a}",
        "its_two_gaugino_Q_variation_coefficient": [[str(matrix[a,b]) for b in range(3)] for a in range(3)],
        "its_Q_variation_units": "hbar*g**2; coefficient multiplies barlambda^B_dot a barlambda^{A dot a}",
        "normalization_required": "no independent homogeneous finite source or classical-partner term in the claimed leading coefficient",
        "check_count": len(checks), "all_checks_pass": all(checks.values()), "checks": checks}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    result = certificate()
    text = json.dumps(result, indent=2) + "\n"
    path = HERE / "chiral_generalized_source_review.json"
    if arguments.check:
        assert path.read_text() == text
    else:
        path.write_text(text)
    print(json.dumps({"check_count": result["check_count"],
                      "all_checks_pass": result["all_checks_pass"]}))


if __name__ == "__main__":
    main()
