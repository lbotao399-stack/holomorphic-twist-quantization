#!/usr/bin/env python3
"""Independent action-sign and universal-representation Ward review.

Uses the author's recorded original angular graph numerators as inputs.
The two-fermion amputation, finite counterterm variations, conversion to
rho/rho^T, and universal Lie-algebra reduction are calculated here without
importing the author Ward calculation. This is not an independent loop
integration or complete-current calculation.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from itertools import product
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent


def add(result, key, value):
    result[key] += value


def trim(polynomial):
    return {key: sp.expand(value) for key, value in polynomial.items()
            if sp.expand(value) != 0}


def tau(word, gamma_five_power):
    """C bar-gamma transport of the complete spinor/flavour transpose."""
    return ((-1)**(gamma_five_power + sum(kind == "V" for kind, _ in word)),
            tuple(reversed(word)))


def raw_majorana_amputation(angular):
    out = defaultdict(lambda: 0)
    number_of_hats = sp.Symbol("number_of_hat_directions")
    for family, rows in angular.items():
        for row in rows:
            coefficient = sp.sympify(row["Gamma_epsilon_coefficient"])
            assert coefficient.subs(number_of_hats, 0) == 0
            finite = -2 * sp.diff(coefficient, number_of_hats).subs(number_of_hats, 0)
            assert finite == sp.sympify(row["finite_coefficient"])
            word = tuple(tuple(letter) for letter in row["ordered_colour"])
            parity = row["gamma5_power"]
            # The kernel at the first original fermion momentum p is
            # antisymmetrized with its literal transpose at -p-q.
            add(out, (row["momentum"], parity, word), finite)
            sign, reversed_word = tau(word, parity)
            if row["momentum"] == "p":
                add(out, ("p", parity, reversed_word), sign * finite)
                add(out, ("q", parity, reversed_word), sign * finite)
            else:
                add(out, ("q", parity, reversed_word), -sign * finite)
    return trim(out)


def independently_varied_counterterms():
    kinetic, vertex, generator = (defaultdict(lambda: 0) for _ in range(3))
    # K = sum_B [A_B A_B + gamma5 (V_B A_B+A_B V_B)].
    # The original gauge generator is T_A=V_A+gamma5 A_A.
    kinetic_words = ((0, (("A", "B"), ("A", "B"))),
                     (1, (("V", "B"), ("A", "B"))),
                     (1, (("A", "B"), ("V", "B"))))
    for first_parity, first_word in kinetic_words:
        assert tau(first_word, first_parity) == (1, tuple(reversed(first_word)))
        for second_parity, kind in ((0, "V"), (1, "A")):
            second_word = ((kind, "A"),)
            parity = (first_parity + second_parity) % 2
            add(kinetic, ("p", parity, first_word + second_word), sp.I)
            add(kinetic, ("p", parity, second_word + first_word), -sp.I)
            add(kinetic, ("q", parity, second_word + first_word), -sp.I)

    # Literal finite local action coefficients from the separate original
    # vertex calculation, with its -g^3/[4(16 pi^2)] Majorana action half.
    # Each tuple is (gamma5 power, ordered flavour word, action coefficient).
    ordinary = (
        (1, (("A", "B"), ("V", "A"), ("V", "B")), -2),
        (1, (("V", "B"), ("V", "A"), ("A", "B")), -2),
        (0, (("A", "B"), ("V", "A"), ("A", "B")), -2),
        (1, (("V", "B"), ("A", "A"), ("V", "B")), -8),
        (0, (("A", "B"), ("A", "A"), ("V", "B")), -6),
        (0, (("V", "B"), ("A", "A"), ("A", "B")), -6),
        (1, (("A", "B"), ("A", "A"), ("A", "B")), -6),
    )
    for parity, word, coefficient in ordinary:
        add(vertex, ("q", parity, word), -sp.I * coefficient / 2)
    # These three original action terms have F_BCA. Convert its sign to
    # the F_CBA convention before the later commutator expansion.
    for parity, word, coefficient in (
            (1, (("A", "B"), ("V", "C")), 3),
            (1, (("V", "B"), ("A", "C")), 3),
            (0, (("A", "B"), ("A", "C")), 4)):
        add(vertex, ("q", parity, word), sp.I * coefficient / 2)

    # delta s Psi = +g^3/(32 pi^2) c F_CBA G_C gamma5 A_B Psi.
    # Its action on the tree kinetic term gives
    # -i/2 [ slash(p)(M+tau(M)) + slash(q) tau(M) ].
    for parity, word in ((1, (("V", "C"), ("A", "B"))),
                         (0, (("A", "C"), ("A", "B")))):
        sign, reverse = tau(word, parity)
        assert sign == 1
        add(generator, ("p", parity, word), -sp.I / 2)
        add(generator, ("p", parity, reverse), -sp.I / 2)
        add(generator, ("q", parity, reverse), -sp.I / 2)
    return {"kinetic": trim(kinetic), "vertex": trim(vertex),
            "generator": trim(generator)}


def rho_transpose_expansion(polynomial):
    """Directly expand into rho and transpose, then eliminate F_CBA.

    [rho_B,rho_A]=F_CBA rho_C and
    [rho_B^T,rho_A^T]=-F_CBA rho_C^T. This route does not use the
    author's split-vector/axial structure-constant elimination.
    """
    out = defaultdict(lambda: 0)
    for (momentum, parity, word), coefficient in polynomial.items():
        for choices in product(("R", "T"), repeat=len(word)):
            factor = coefficient / 2 ** len(word)
            changed = []
            for (kind, label), choice in zip(word, choices):
                if kind == "V" and choice == "T":
                    factor = -factor
                changed.append((choice, label))
            positions = [index for index, (_, label) in enumerate(changed) if label == "C"]
            assert len(positions) <= 1
            if not positions:
                add(out, (momentum, parity, tuple(changed)), factor)
                continue
            index = positions[0]
            choice = changed[index][0]
            sign = 1 if choice == "R" else -1
            for commutator_sign, replacement in (
                    (1, ((choice, "B"), (choice, "A"))),
                    (-1, ((choice, "A"), (choice, "B")))):
                complete = tuple(changed[:index]) + replacement + tuple(changed[index + 1:])
                add(out, (momentum, parity, complete), factor * sign * commutator_sign)
    return trim(out)


def word(text):
    assert len(text) == 6
    return tuple((text[index], text[index + 1]) for index in range(0, 6, 2))


def universal_relations():
    # The first two follow by swapping the summed B,C in F_CBA.
    # The last two are centrality of the representation Casimir and
    # centrality of its transpose, with no equality between them imposed.
    return [
        {word("RBRATB"): 1, word("RARBTB"): -1,
         word("RBTBTA"): -1, word("RBTATB"): 1},
        {word("TBTARB"): 1, word("TATBRB"): -1,
         word("TBRBRA"): -1, word("TBRARB"): 1},
        {word("RARBRB"): 1, word("RBRBRA"): -1},
        {word("TATBTB"): 1, word("TBTBTA"): -1},
    ]


def run():
    source = json.loads((HERE / "nonabelian_gauge_ward.json").read_text())
    raw = raw_majorana_amputation(source["angular"])
    counterterms = independently_varied_counterterms()
    full = defaultdict(lambda: 0)
    for part in (raw, *counterterms.values()):
        for key, value in part.items():
            add(full, key, value)
    expanded = rho_transpose_expansion(trim(full))
    relations = universal_relations()
    coefficients = {
        ("p", 0): (sp.Rational(1, 12), -sp.Rational(1, 12),
                   -sp.Rational(1, 12), sp.Rational(1, 12)),
        ("p", 1): (0, 0, -sp.Rational(1, 4), -sp.Rational(1, 4)),
        ("q", 0): (sp.Rational(7, 24), -sp.Rational(7, 24),
                   -sp.Rational(7, 24), sp.Rational(7, 24)),
        ("q", 1): (0, 0, -sp.Rational(1, 2), -sp.Rational(1, 2)),
    }
    records = []
    all_words = {key[2] for key in expanded} | {entry for relation in relations for entry in relation}
    for (momentum, parity), values in coefficients.items():
        target = {entry: sum(coefficient * relation.get(entry, 0)
                             for coefficient, relation in zip(values, relations))
                  for entry in all_words}
        for entry in all_words:
            assert sp.expand(expanded.get((momentum, parity, entry), 0) / sp.I
                             - target[entry]) == 0
        records.append({"momentum": momentum, "gamma5_power": parity,
                        "coefficients_of_four_universal_zero_relations": [
                            str(value) for value in values],
                        "all_ordered_rho_transpose_coefficients_match": True})
    return {"schema": "stage31-independent-nonabelian-gauge-Ward-review-v1",
            "all_checks_pass": True,
            "input": "Original four-family angular graph data from nonabelian_gauge_ward.json",
            "original_action_breaking_signs": {
                "linear": "-g c^A Psi^T C_d hat_gamma^m gamma5 rho_A^A partial_m Psi; Fourier derivative on the second original fermion gives -i g hat_slash(k_second) gamma5 rho_A^A",
                "nonlinear": "+g^2/2 c^A V_hat_m^B Psi^T C_d hat_gamma^m ([rho_B^A,rho_A^A]-gamma5 {rho_A^A,rho_B^V}) Psi",
                "derivative_ghost_term": "zero because C_d hat_gamma^m gamma5 rho_A^A is symmetric as a complete Majorana/flavour matrix",
                "original_Majorana_half_retained": True},
            "independent_two_fermion_amputation": "kernel(p,q)-kernel(-p-q,q)^T, with p the first original external fermion momentum",
            "independent_kinetic_variation": "i [slash(p)(K G_A-G_A K)-slash(q) G_A K], K=sum_B(G_B^2-(rho_B^V)^2)",
            "independent_generator_variation": "-i/2 [slash(p)(M+tau(M))+slash(q)tau(M)], M=F_CBA G_C gamma5 rho_B^A",
            "finite_counterterms_reconstructed_from_actions": {
                name: [{"momentum": key[0], "gamma5_power": key[1],
                        "ordered_colour": key[2], "coefficient": str(value)}
                       for key, value in sorted(part.items())]
                for name, part in counterterms.items()},
            "universal_rho_transpose_reduction": records,
            "representation_scope": "arbitrary representation matrices of the stated gauge Lie algebra, including reducible complex representations and arbitrary unitary matter bases; no equality between the Casimir matrix and its transpose is required",
            "not_independently_recomputed": "original loop integrals and graph census; external-hatted tensor amplitudes; other Slavnov-Taylor channels; composite/current matching; complete physical Q1"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    report = run()
    encoded = json.dumps(report, indent=2, sort_keys=True) + "\n"
    target = Path(__file__).with_suffix(".json")
    if args.check:
        assert target.read_text() == encoded, "independent nonabelian Ward review changed"
    else:
        target.write_text(encoded)
    print(json.dumps({"all_checks_pass": True,
                      "universal_momentum_chirality_blocks": 4,
                      "action_counterterm_variations": 3,
                      "symmetric_Casimir_assumption": False}))


if __name__ == "__main__":
    main()
