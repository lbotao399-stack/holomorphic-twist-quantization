# Transfer corrections and proof status

This note accompanies `quantum-comparison-repairs.tex`. It uses the original monograph's fields, superpotential normalization and formal loop parameter. It records proved corrections; it does not certify the unrelated component identities needed for a universal graph-by-graph theorem.

## Corrections to the existing statements

1. **Bogoliubov normalization (equation `eq:bogoliubov`).** For `S = exp(I/hbar)`, the relative-S-matrix derivative is `hbar^{-1}` times the effective-action derivative. Multiply the first two S-matrix expressions by `hbar`. Keep the effective-action derivative and the normalized insertion/pushforward formula unchanged.

2. **Non-closed operators.** The quantization theorem over a square-zero source with zero source differential directly treats closed insertions. The appendix gives a square-zero differential graded source pair with an explicit sign check, and also derives the chain identity directly from the finite-scale pushforward. It includes every cochain without imposing a false closedness assumption.

3. **Classical versus quantum exactness (`thm:obs`, item 3; stage8 Theorem D, item 4).** A classically exact operator admits an exact quantum completion. A specified quantum completion need not be exact. The appendix gives the obstruction equation at every loop order and explicitly checks the first two orders. A free chiral letter multiplied by `hbar` already disproves the original unrestricted implication.

4. **Formal superpotential ambiguity (`thm:comparison`, item 1).** The displayed `H^0` is a tangent-space quotient. It does not make every coefficient of the entire formal superpotential unique modulo the fixed classical orbit tangent. The explicit three-adjoint example uses the formal substitution `gamma_1 -> exp(hbar) gamma_1`, `gamma_2 -> exp(-hbar) gamma_2`, which preserves the N=4 cubic but changes an allowed second-order deformation by `3 tr(gamma_1^3)`. The latter is outside the one-dimensional classical orbit tangent. The all-order ambiguity must include the formal flavour action and BV homotopies.

5. **Vanishing `H^0` and scheme independence (`thm:comparison`, item 2).** Vanishing invariant `H^0` gives a homotopy to the direct theory at the original superpotential. It permits choosing the comparison with no superpotential shift. It does not force literally identical coefficients in every raw subtraction prescription. The appendix proves the all-order rigidity by successive local canonical homotopies.

6. **Raw loop operators versus spectral-sequence differentials.** The appendix expands the comparison chain map through two loops. At one loop the correction is a classical chain homotopy; at two loops there are additional terms involving the first quantum correction to the comparison map. Equality on every BPS page is the invariant conclusion. Raw `s_n` equality needs a specified adapted scheme and additional work.

## Precisely stated hypotheses

- The observable comparison uses complete formal complexes in nonnegative powers of `hbar` and formal interaction couplings, and a classical quasi-isomorphism on the same chosen observable space. The mapping-cone induction proves completed quantum equivalence without an unproved strong-convergence claim.
- Strict support and factorization statements use properly supported parametrices. A finite positive heat scale has Gaussian tails. Ordinary multiplication of finite-scale representatives is not automatically the factorization product.
- Source-dependent renormalization permits operator mixing and contact counterterms on both sides. Bulk power-counting renormalizability is not by itself a proof that arbitrary source insertions need no subtraction. Comparison remains valid with renormalized source insertions; a universal counterterm-free insertion claim is an additional analytic theorem.
- The deformation classification used here is the massless marginal admissible sector. Dimensionful spurions require a different enumeration and are not silently covered.
- Existence at a fixed nilpotent supercharge does not prove extension to all physical supersymmetry ghosts. Start from an independently constructed physical quantum solution and restrict it, then apply transfer and finite-coupling matching. This logical order avoids circularity.
- Passing from the combined gauge-BRST-plus-supercharge complex to the supercharge complex on physical operators is a relative-BRST statement with its own resolution/cohomology assumptions. It is not supplied automatically by a quasi-isomorphism of unrestricted BV observables.

## What this appendix proves

The normalization, source-pair identity, finite-scale pushforward chain identity, exact-completion recursion, formal stabilizer counterexample, all-order formal rigidity, and completed-complex comparison under the explicitly stated local-transfer hypotheses are fully written out. It adds no new field normalization and requires no finite-momentum numerical test as evidence for a universal polynomial identity.

## What it deliberately does not claim

It does not establish the full-supersymmetry anomaly classification, prove every component identity for arbitrary gauge representations, or prove that every arbitrary derivative source insertion is ultraviolet finite without counterterms. Those issues belong to their respective existence, component-graph and analytic arguments. They must remain hypotheses wherever not independently proved.
