# Stage 48. Compact and curved quantum twists

[Original rubric](../SCORE.md) · [Flat ABJM](../stage47/README.md) · [Physical BMHV calculation](../stage43/README.md)

**F3 moves from 0 to 3.** There are exact results outside the flat perturbative non-Abelian setting in both four and three dimensions. The comparison uses the indicated cycles, observables and compact global forms. No conclusion for arbitrary curved backgrounds or every nonperturbative gauge theory is needed for this item.

| Physical problem | Derivation | Exact replay |
|---|---|---|
| Nonrenormalizable $W=Y^I f_I(X)$ on a compact Kähler surface | [Physical finite-mode Ward identity](KAHLER.md#4-the-physical-integral-at-every-spectral-cutoff), [holomorphic cotangent integral](KAHLER.md#3-what-the-holomorphic-integral-computes), [branch values](KAHLER.md#5-evaluate-the-integral-including-ramification) | [Pfaffians, 330 ramification tests and 188 coupled residues](residue.log) |
| Same polynomial gradient on K3 and a four-torus | [Harmonic fermions and both traces](CY.md) | [Two-variable gradient and separate Grassmann checks](cy.log) |
| Opposite-level ABJM, compact product group at rank one | [Magnetic lift and product](COMPACT.md#3-flux-and-the-composite-operator), [quadratic refinement](COMPACT.md#2-which-flat-sectors-have-a-sign) | [Derivative lifts and 14,572 nonzero products](curved.log) |
| ABJM on degree-$p$ circle bundles | [Off-shell reduction](SEIFERT.md), [spin phase, counterterm and Bethe trace](SEIFERT.md#3-the-finite-contact-term) | [48,438 exact comparisons](finite.log) |
| Four-dimensional compact Maxwell theory | [Affine complex, sector weights and the auxiliary contour](MAXWELL.md) | [Off-shell coefficient check and flux lattices](maxwell.log) |

Run from the repository root using Python 3.13.2 and SymPy 1.14.0.

~~~sh
python3 stage48/check.py
python3 stage42/score.py
~~~

The scalar ratios agree at every complete spectral cutoff and have the displayed limit. The Maxwell flux sum is a zero-mode-saturated observable. The ABJM trace is in the CKW determinant prescription with the indicated compensating level. The BMHV arguments concern local subtractions. Compact contour, magnetic lattice and torsion phases are additional physical inputs. In the locally interacting non-Abelian ABJM calculation [Stage 47](../stage47/README.md) works at zero magnetic flux.
