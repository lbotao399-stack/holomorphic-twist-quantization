# Independent review of the strict open-tensor rank-three forests

## Reviewed conclusion

For the original \(\mathfrak f^A\bar\lambda^B\bar\lambda^E\)
source into a gaugino and a barred vector, the strict minimal-subtraction
proper forests have zero total coefficient of the explicit rank-three
state invariant in the mass-independent cubic Taylor term. The zero
holds separately for the source-defect and action-breaking families and
for each of the two original proper-subgraph placements. It holds before
the remaining scalar cograph integral is evaluated.

The raw coefficient was already zero on its own scalar-moment labels.
The new proper-forest calculation therefore closes that missing
operation for this selected tensor coefficient. Finite symmetry-restoring
source terms, the full source/partner identity, and the physical charge
are not inferred from this result.

## 1. The open Clifford operation was checked before accepting the sum

Ownership of gamma indices alone is insufficient to decide which
hatted-dimension factors belong to an inner pole. For example, an open
inner tensor with coefficient \(1/\epsilon\),

\[
\frac1\epsilon\sum_a\Gamma_a\otimes\Gamma_a,
\]

can be sewn to an outer identity or to an outer rank-three matrix. The
complete contractions are respectively

\[
-\frac{d-4}{\epsilon},
\qquad
\frac{(d-4)-6}{\epsilon}\Gamma^{[bcd]}.
\]

Taking the pole after this sewing would delete finite coefficients

\(2\) and \(-2\), respectively, that must survive the original
open inner pole operation. A cograph identity can be invisible in the
list of hatted gamma letters. The full original spinor path is therefore
required.

The new implementation resolves this issue in two stages. It first
expands each actual inner Clifford segment, keeping all antisymmetric
ranks and all open spinor ends. It counts only metric components already
closed at this stage as internal dimension factors. It then sews each
inner antisymmetric matrix between its actual outer words. Dimension
factors first created by that sewing remain outside the inner pole.
Rank-two inner source matrices are retained and can produce the final
rank-three state invariant.

The separate [boundary certificate](high_rank_forests_boundary.py)
checks all 376 original spinor paths, including every zero-letter edge,
in the 102 graph/proper-subgraph combinations. No two inner gamma-bearing
segments are separated by an outer edge. Among the hatted vector lines,
39 are inner and 23 are outer; no outer line has both endpoint vertices
inside. These facts justify the scoped use of the algorithm on these
graphs. They are not assumptions about arbitrary graphs. Both invalid
sewing examples above are retained as negative controls.

I also tested three dimension assignments independently of the author's
checker. An adjacent inner contracted pair gives one internal dimension
factor. The same pair outside gives one outer factor. If the nodes are
inner-owned but their Gaussian pairing is outer, the factor remains
outer. All three exact results agree with the implementation.

## 2. Forest coverage and dimensional bookkeeping

All 51 retained graphs have theta topology. The two implemented proper
cycles share the distinguished massless path and are overlapping, so
their simultaneous product is not an allowed forest. The third cycle
contracts to a single massless propagator with a polynomial numerator;
its cograph is a scaleless tadpole in the declared prescription. The
third cycle is not silently claimed absent from the graph.

The denominator engine retains both

\[
\widehat k\cdot\widehat q
\quad\hbox{and}\quad
\widehat q^{\,2}
\]

in every proper Taylor expansion, with the original line ownership.
Their outer Gaussian pairing flags survive even when the denominator
line is internal. The one-loop inner and outer radial factors retain
their separate mass powers; every pair whose total is zero is considered.

An independent numerator-degree upper-bound count gives 57 inner cases
of ultraviolet degree zero, 28 of degree one, 15 of degree two, and two
of degree three. Auxiliary-mass source terms therefore cannot be
excluded by a blanket degree argument. In the actual nonzero recorded
graph moments the surviving mass pair is \((0,0)\); this is an output
of the calculation, not a restriction imposed on the integrand.

The inherited finite internal-dimension subtraction is a different
operation from strict minimal subtraction. The new strict mode selects
only negative epsilon powers of the complete open coefficient. The
finite-internal mode is separately labelled as a diagnostic and is not
used to identify the physical recovered source.

## 3. Independent complete reaggregation

[high_rank_forests_review.py](high_rank_forests_review.py) parses the
individual compressed graph records with a separate exact accumulator.
It does not call the graph engine's merge routine or the author's forest
checker. Family, proper-subgraph placement, colour tensor, all eight
barred momentum exponents, epsilon order, scalar monomial, and all
original output entries stay distinct.

| Source label | Nonzero graph Laurent entries | Nonzero graph outer-moment tensors | Distinct outer-moment slots | Nonzero totals |
|---|---:|---:|---:|---:|
| 000 | 3,584 | 896 | 112 | 0 |
| 001 | 8,448 | 2,176 | 160 | 0 |
| 010 | 8,448 | 2,176 | 160 | 0 |
| 011 | 3,584 | 896 | 112 | 0 |

The outer-moment keys include the residual dimension power, the exact
outer radial integral, the inner pole order, and both complementary
mass powers. Their separate cancellation is stronger than agreement of
a finite Laurent truncation. Every one of the 204 prepared individual
graph poles also has zero mass-logarithm coefficient after the raw
graph and its two proper insertions are combined.

## 4. Independent comparison with the massless original witness

The original isolated witness has an independent off-shell massless
calculation in [high_rank_kite.md](high_rank_kite.md). Its two open
triangle poles were obtained directly, with the source tensor and
charge-conjugation ordering preserved. The prepared scalar poles there
are

\[
\frac1{12\epsilon^2}-\frac1{18\epsilon}.
\]

The original word, Wick orbit, and barred tensor multiply these by

\(i\epsilon^{\dot b\dot e}/4\), with the repository's original
`EPS_UP` convention. Thus the complete original-index witness poles are

\[
i\epsilon^{\dot b\dot e}\delta_{AD}
\sum_{x,y,z}F_{Bxy}F_{Cxz}F_{Eyz}\,
p^2\lambda_-^C(p)\mathfrak f^D_{\rm lin}(v)
\left(\frac1{48\epsilon^2}-\frac1{72\epsilon}\right)
\]

in units \(g^3/(16\pi^2)^2\), still multiplying the explicit
rank-three state invariant.

The independent reviewer checks this as a polynomial in all eight
barred external momentum components for all four source dotted choices,
all sixteen original output entries, and both pole orders: 128 exact
polynomial comparisons. Every comparison passes. This tests the
normalization against the separately calculated massless open poles,
not merely against another routing of the same forest engine. The
separate finite constants of the massive Taylor and massless
rearrangements are not equated.

## 5. Conclusion and reproduction

I found no unresolved error in the scoped strict-open-MS proper-forest
calculation. The boundary restrictions, open-rank retention, hatted
denominator terms, auxiliary-mass bookkeeping, full polynomial coverage,
independent reaggregation, and massless-witness pole normalization are
all accounted for. The raw and strict proper-forest rank-three
coefficients cancel without choosing a dimensional continuation of the
state invariant.

This review does not supply finite symmetry-restoring source/action
insertions or the complete physical \(Q_2\).

```bash
python stage29/high_rank_forests_boundary.py --check
python stage29/high_rank_forests_review.py --check
```
