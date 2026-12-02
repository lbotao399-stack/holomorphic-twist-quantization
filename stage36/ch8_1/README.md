# Stage 36 / ch8_1 — audit item Ch8-1: general N=1 deformation cohomology through the twist

Request: `CLAUDE_CALCULATION_AUDIT_AND_HELP_REQUEST.md`, Part IV, and the tag `% [CLAUDE-AUDIT: Ch8-1]` at
`article_current/sec6_existence.tex:130` (after `thm:comparison`): integrate the full general-N=1 deformation cohomology
(non-canonical Kähler K, field-dependent gauge kinetic f_AB(Φ) = τ_AB(Φ), higher-derivative terms) from `stage32/`.

**Verdict: completed (integrated).** Sources: `stage32/deformations.tex` (+ `checks/`), `stage34/abelian/abelian.tex`.
Conventions C135 (∇ = ∂ − igV); letter dictionary λ̄ ↦ −½∂₊c of `prop:bps-letter-dict` (stage32 used the pre-C111
sign w = +½∂₊c; formulas quadratic in w are unchanged, the general potential is written P(γ, −½∂₊c)).

## Files

| file | content |
|---|---|
| `article_rewrite/ch07c_deformations.tex` | new chapter (Chapter 8 of the rewrite), `\input` after `ch07_all_loop` |
| `deformations_for_author.tex` | drop-in for the author's live article: PART A (summary theorem `thm:gen-def-summary`, for sec6 §8.2 after `ex:n4-stabilizer`), PART B (Appendix D, `app:gen-def`, full text with proofs) |
| `make_fragment.py` | builds the fragment from the chapter, replacing rewrite-only labels by the author's equivalents |
| `check_fragment_refs.py` | every `\ref`/`\eqref`/`\cite` of the fragment resolves in the live `main.aux`/bibliography or in the fragment; no label clashes |
| `build_fragment_test.py`, `build/fragment_test.pdf` | standalone build in the author's live preamble: 0 errors, 0 Overfull, 0 undefined |

The Jacobian-ring table was re-run (copy of `stage32/checks/jacobian_ring.py` in a scratch directory, 19 MB):
identical to the stored JSON; the non-quasi-homogeneous Milnor number 11 also follows from Kouchnirenko's formula.

## Statements and status (labels as in the chapter and in the fragment)

| label | statement | status |
|---|---|---|
| `def:dfm-deformation`, `prop:dfm-hierarchy` | first-order deformations = H⁰ of ŝ on integrated operators (constant source J, J² = 0) | proved |
| `thm:dfm-obstruction`, `eq:dfm-milnor` | obstructions = page differentials d_r; Milnor sequence | proved |
| `cor:dfm-ct-extension` | extension of a finite counterterm ħⁿδS_n through n−1 orders | proved |
| `lem:dfm-localization` | evaluation at ξ⁻ = 1 = inverting ξ; kernel = ξ-torsion; pages | proved |
| `thm:dfm-classical` (1)(2)(3), `tab:dfm-dictionary` | D-terms/chiral F-terms ξ-torsion via Ψ_{K,F}; antichiral F-terms ↦ −∫Ω∧[P(γ,−½∂₊c)]; Brandt (7.6) for semisimple g | proved (cites Brandt, LLC (3.8), (3.11), (3.19)–(3.21)) |
| `prop:dfm-nonren` | twisted non-renormalization of arbitrary potentials | proved |
| `thm:dfm-twist`, `cor:dfm-unobstructed` | T_twist,ħ on integrated operators: quasi-isomorphism of deformation complexes; potential and ξ-torsion deformations extend to all orders | proved for the base theories of Ch. 7 |
| `prop:dfm-jacobian`, `ex:dfm-jacobian`, `tab:dfm-jacobian` | Euler–Lagrange test, Jacobian ring | proved / computed |
| `prop:dfm-taubar`, `ex:dfm-taubar` | field-dependent antichiral gauge kinetic function (u(1) + neutral matter) | proved (sufficiency of the K-part now written out) |
| `prop:dfm-redef` (1)(2) | redefinitions 𝓜(u); flavour rotations carry no loop correction, ŝ^hol𝓜(m) = −∫[m·W̄(ħ)] exactly | proved; (2) is a new weight/content proof (stage32 derived it from the sketched anomaly formula) |
| `rem:dfm-anomaly` | one-loop anomaly of nonlinear u, coefficient −g²/64π² | sketch (form fixed by momentum conservation; descent step sketched) |
| `prop:dfm-path`, `ex:dfm-kahler`, `ex:dfm-konishi` | Q₋-exact couplings move by a homotopy; pages unchanged | proved (restated so that Lemma 1.7 of stage32 is not needed) |
| `rem:dfm-general-base` | twist of a non-renormalizable base, existence, counterterms, β_W̄ | sketch (stage32 Lemma 1.7 and its consequences) |
| `prop:dfm-fi`, `thm:dfm-reductive` | FI and kinetic mixing ξ-torsion; reductive admissible cohomology (stage34 `ab:thm-def`) | proved |
| `rem:dfm-charges` | matched data (W̄(ħ),τ(ħ),λ(ħ)); linearized-anomaly obstruction, U(1) example (=6) | remark |
| `subsec:dfm-open` | seven open calculations | open |

## Edits outside the new chapter (article_rewrite)
main.tex (one `\input`), build_chapters.py (CHAPTERS renumbered: ch08_deformations … ch15_conclusion; the old
tracked `chapters/ch08_workflow…ch14_conclusion.{tex,pdf}` become stale at the next build), notes/check.py,
notes/story.json (two elements), ch01 (one roadmap sentence), ch10 (one sentence, own paragraph), ch07 (footnote of
thm:def: pointer + sign `−∫Ω∧[δW̄]`; proof of thm:def(2): pointer to prop:dfm-redef(2)).

## Conflicts / observations for the author
1. Footnote of `thm:def` (live sec6 line ~128): antichiral F-terms project onto **−**∫Ω∧[δW̄(γ)] (S_hol ⊃ −∫Ω∧[W̄]).
2. `appendix_def.tex` eq:app-deg-minus1 defines 𝓜(m) = +∫Ω∧[mγβ], sec6 eq:flavour-cochain defines 𝓜(m) = −∫Ω∧[mγβ];
   eq:app-swbar-action is consistent with sec6 once the sign is tracked, but the two definitions should agree.
3. `appendix_def.tex` eq:app-master-balance reads ν_sum + d₊ + 2d_∂̄ = 2; subtracting its own two equalities gives
   ν_sum + d₊ = 2 (as in our Appendix C), and the stated form would exclude the ∂̄-kinetic terms that Lemma enum lists.
4. stage32 Prop 1.9(2) necessity ("no part depending on w alone") is insufficient when W̄ has terms linear in γ; the
   chapter states it for W̄ of degree ≥ 2 in γ in every monomial.
