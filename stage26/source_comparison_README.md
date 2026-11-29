# Stage 26: source locality, superpotential contraction, contact chains, and exact order-g³ BMHV graphs

This stage addresses four mathematical items in [SCORE.md](../SCORE.md).
The original action and earlier engines remain unchanged. Every new numerical
claim has an executable certificate and its complete recorded output.
The all-order conclusions additionally have proofs; they are not inferred
from finitely many loop examples.

## Substantive score changes

| Item | Before | After | New result |
|---|---:|---:|---|
| A3 Regularized local composite insertions | 2/3 | 3/3 | Source-valued local renormalization on the full coefficientwise finite-jet space; no finite preserved operator sector is required. |
| D3 All-length split contact reduction | 3/4 | 4/4 | Exhaustive original-action terminal argument for the exceptional antichiral contact chain, with its nonzero raw remainder retained. |
| E4 Higher-order DR computation | 0/2 | 1/2 | Exact one-loop order-\(g^3\) original-field source channels, including the field-strength–gaugino channel and all necessary source/action insertions in a stated finite prescription. |
| F1 Superpotential in manuscript normalization | 2/4 | 4/4 | Complete charge certificate and explicit local contraction of the positive-charge remainder for arbitrary invariant cubic matter tensors, at every perturbative order. |
| **Total** | **65/100** | **70/100** | **Five points from mathematical work; write-up scores remain unchanged.** |

The additional current-triangle and finite current-allocation calculations
below receive **zero points**. They are prerequisites for the still-open
matter-composite calculation, not a substitute for it.

## 1. Local sources without a preserved finite-jet sector

[source_locality.md](source_locality.md) constructs insertions over each
finite nilpotent source algebra, proves compatibility as the source list
and source order increase, and proves locality coefficient by coefficient.
For a connected graph with \(\ell\) loops, \(m\) uncontracted legs, and
source valences \(m_a\), its bulk-vertex bound is

\[
V_{\mathrm{bulk}}\leq 2\ell+m-2+\sum_a(2-m_a).
\]

Every fixed formal coupling coefficient also has bounded field arity.
Together with the shrinking-kernel Taylor bound from Stage 22, this
extends the local counterterm and source-adaptation recursion to every
finite local input. It keeps the actual Ward differential and
multiple-source contact terms.

The scalar contact terms are computed without deleting any external field:

\[
[\varepsilon^0]\int K_\varepsilon(x)^2e^{p\cdot x}\,d^4x
=\frac{(p^2)^2}{512\pi^2},
\]

\[
[\varepsilon^0]\int K_\varepsilon(x)K_\varepsilon(y)K_\varepsilon(x-y)
 e^{p\cdot x+q\cdot y}\,d^4x\,d^4y
=\frac{(p^2+p\cdot q+q^2)^2}{648\pi^2}.
\]

[source_contact_jets.py](source_contact_jets.py) gives **294 exact checks**
and three nonzero controls, using independent Gaussian elimination,
moment recursion, direct integrals, and differentiated-edge identities.

## 2. All-length contact chains from the original fields

[audit_contact_chains.md](audit_contact_chains.md) retains the full
antichiral-superpotential contact tree. It has three nonzero original-field
terms, containing either \(\phi\phi\) or \(F^\ddagger c\).
Both \(\phi\) and \(F^\ddagger\) have identically zero ordinary split
contraction with every one of the forty coordinates, in both endpoint
orders. Their heat partners and the complete nine ordered \(F\)-vertex
rows are computed from the action.

A stranded \(\phi\phi\) pair needs two marked edges. A stranded
\(F^\ddagger\) consumes the sole marked edge, reaches another \(F\), and
cannot continue through either permitted \(F\)-vertex. This exhausts the
exceptional branch at every graph length. It supplies the previously
missing action-derived contact-chain certificate without imposing a
restriction on internal fields.

The script evaluates **720 ordinary pairings**, **160 marked pairings**,
all **nine** relevant vertex rows, and the **three** nonzero raw terms.
The endpoint condition is precisely the existing covariant-letter
condition; arbitrary sources containing the stranded fields remain
outside this theorem.

## 3. Superpotential independence with an explicit local primitive

[superpotential_proof.md](superpotential_proof.md) fixes the original
manuscript coefficients in

\[
(Q_{\mathrm{BV}}+Q_-)
\left(-\frac{i}{\sqrt2}\psi_+^I\partial_IW\right)
=F^I\partial_IW
+\frac12\epsilon^{ab}\psi_a^I\psi_b^J\partial_I\partial_JW.
\]

The full action has no negative-charge vertex, every split contraction
is neutral, and each cubic \(W\)-vertex has charge two. The two charged
free doublets give an explicit local contracting operator, including all
jets. Its free perturbation series terminates at fixed field degree;
the interaction and quantum recursions terminate at each fixed formal
order. Thus every positive-charge local remainder is removed by a
specified local recursion, and the matched charge-zero \(Q_n\) is
independent of \(W\) for every \(n\), with \(\bar W\) retained.

[superpotential_charge.py](superpotential_charge.py) passes **31 grouped
checks**, including all **477** cubic monomials, **40** independent free
variations, five exhaustive \(40^2\) contraction scans, **202**
positive-charge polynomial homotopy checks, and eight marked bubbles.
The representation argument uses field types and invariant tensors,
rather than a sampled colour algebra.

The result covers the existing massless cubic scope. A formal quadratic
chiral mass has the separate positive-charge extension explained in the
proof. Linear superpotentials and changes of expansion vacuum are not
included.

## 4. Exact one-loop order-g³ dimensional regularization

[dr_g3_engine.py](dr_g3_engine.py) reuses the original Wick, Grassmann,
colour, and hatted-Clifford enumeration while rebuilding the vertices
from the exact manuscript matrices. [dr_g3_tensors.py](dr_g3_tensors.py)
uses integer real and imaginary arrays with exact denominators. Before
each machine-integer operation, a Python-integer bound excludes overflow.
There is no floating-point coefficient arithmetic. Independent rational
tensor contractions and range-failure controls verify that kernel.

The dimension-dependent angular denominators are retained through the
finite extraction. The direct closure and the action-breaking double
insertion are stored separately, including each source's linear and
nonlinear terms. The field-strength source is odd, so the source-first
double insertion has the required minus sign.

The finite prescription is explicit: \(b=0\),
\(a=-c_2/(24\pi^2)\), and
\(\delta\mathcal O_{\mathrm{fin}}=\delta P_{\mathrm{fin}}=0\), in the
notation and normalization of Stage 25. This accounts for the possible
restoring-action bracket with the \(\lambda_-^\ddagger\) part of
\(\mathfrak f\); it does not mistake an antifield completion for a
field-only source.

| Certificate | Output retained |
|---|---|
| [audit_dr_g3.py](audit_dr_g3.py), [JSON](audit_dr_g3.json) | Every dotted \(\bar\lambda\bar\lambda\to\Lambda VV\) pair, external spinor/vector component, colour tensor, and \(\Delta_0\) placement; a nonzero mixed-source control after Lie-colour contraction. |
| [audit_dr_g3_f.py](audit_dr_g3_f.py), [JSON](audit_dr_g3_f.json) | Both \(\mathfrak f\bar\lambda_{\dot a}\to\Lambda\Lambda V\) channels, all original output components and colour tensors, with separate direct and double insertions. |
| [dr_g3_scope.py](dr_g3_scope.py), [note](dr_g3_scope.md) | Independent exhaustive one-particle-irreducible topology enumeration, Fierz identity, and full-dimensional finite-part audit. |
| [dr_g3_f_vertices.py](dr_g3_f_vertices.py), [note](dr_g3_f_vertices.md) | Exact linear/nonlinear source and three-gluon vertices, original-action normalization, odd-source sign, and restoring prescription. |
| [dr_g3_f_scope.py](dr_g3_f_scope.py) | Independent field-species enumeration for all four field-strength source families, including quartic/ghost exclusion. |

The raw tensor results have the stated finite prescription. This is
partial E4 credit: it does not compute all \(g^3\) channels, two loops,
or the general antifield-dependent differential.

For each dotted field-strength source, the answer retains eight unreduced
colour tensors and all 64 external spinor/vector entries per tensor;
36 finite entries are nonzero. The poles vanish separately in all four
source/rank families and in each contributing vertex sequence. The
four barred-gaugino pairs vanish in all six colour structures and all
64 entries. Both computations have nonzero controls after an explicit
Lie-colour contraction.

The full massive radial integral is also checked. Its rank-dependent
factor cancels the angular denominator's dimension dependence. The
common-denominator extraction agrees with it because the constant
numerator vanishes separately at each angular rank. Expanding the
angular pole factor alone would not determine the full finite part of
a non-evanescent numerator.

## 5. Additional unscored matter-current work

[dr_matter_current.py](dr_matter_current.py) supplies **410 exact checks**
of the BMHV current triangle and dimensional moments.
[superpotential_current_allocation.py](superpotential_current_allocation.py)
supplies **ten exact exterior-algebra checks** of the finite non-Abelian
current counterterm. The latter resolves the factor of three between
the bare consistent chiral triangle and the gauge-preserving current
prescription, retaining the necessary cubic connection term.

Neither packet supplies the supersymmetric
\(\bar\phi\widehat\psi_+\) source matching. E2 and E3 are unchanged.

## Reproduction

Tested with Python 3.12.14, NumPy 2.3.5, and SymPy 1.14.0.

```bash
python3 -m pip install -r stage26/requirements.txt
python3 stage26/run_all.py --check
```

The runner executes each certificate in a fresh interpreter and verifies
that every recorded JSON output reproduces byte for byte. Individual
scripts also run from the repository root or from their own folder.
The two internal reviews are
[superpotential_peer_review.md](superpotential_peer_review.md) and
[superpotential_g3_review.md](superpotential_g3_review.md). They are
internal checks, not the external reproduction scored under G3.

The relative-BRST assumptions in B1, unrestricted source cancellation in
B4, the full formal flavour action in B3, matter composite matching in
DR, and the standard-gauge higher-loop representative remain open.
No score is taken from the write-up or reproducibility categories.
