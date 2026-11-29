# The summed rank-three coefficient of the raw cubic local source term

**Subsequent result.** The [subsequent strict proper-forest sum](high_rank_forests.md) and [complete remaining-rank audit](high_rank_four.md) now close the original cubic local coefficient with strict pole preparation. This file preserves the raw calculation and its original scope; finite restoring source/partner matching remains separate.

For the original source
\(\mathfrak f^A\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}\),
the complete mass-independent cubic local Taylor coefficient multiplying
the rank-three state invariant is **zero** in each raw two-loop family
separately. All four dotted input assignments, all original external
spinor/vector entries, all original colours, and all eight independent
barred momentum components are retained.

This statement concerns the coefficient at \(g^3\), total external
momentum degree three, and auxiliary-mass power zero. It does not identify
the full nonexceptional-momentum amplitude, the terms at other Taylor
degrees multiplied by auxiliary-mass powers, the proper source forests,
or the restored physical \(Q_2\).

The [exact summary](high_rank_sum_summary.json) identifies each compressed
full audit and its SHA256. The complete graph records are preserved in
four deterministically compressed JSON files. Their zero sums are
independently reaggregated by
[high_rank_sum_review.py](high_rank_sum_review.py), which also compares
the component-polynomial construction with the original two-vector
routing. The [moment-ledger calculation](high_rank_sum_moments.py)
keeps the scalar integrals unevaluated.

## 1. Exact target and cancellation

The state invariant is the original terminal tensor

\[
\sum_{a,b,m}(s_0^T\widehat C\Gamma^{[abm]}s_0)^2.
\]

No value, dimension polynomial, or epsilon expansion is assigned to it.
The two calculated families are

\[
[E_{\mathfrak f^A\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}}]
\cdot\Gamma^{(2)},
\qquad
[\Delta^{(0)}\otimes
\mathfrak f^A\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}]
\cdot\Gamma^{(2)},
\]

with original external fields \(\Lambda^C_c(p),V^D_\nu(v)\).
In the raw, mass-independent, total-momentum-degree-three Taylor
coefficient, both coefficients of the displayed state invariant are
exactly zero. The two families are summed separately. No cancellation
between the evanescent source and the action-breaking insertion is
assumed.

The initially integrated arrays vanish in every coefficient through
epsilon degree zero, including double poles, simple poles, scale
logarithms and zeta terms. The subsequent moment ledger checks the
stronger cancellation with the scalar integrals still unevaluated and
the explicit \(d-4\) powers still formal. This stronger statement is
confined to the same cubic, mass-independent local Taylor coefficient.

## 2. Complete original graph census

The numbers below apply to each dotted input assignment. The original
source construction proves that changing the dotted indices changes
the tensors, not the graph metadata; the program nevertheless executes
all four assignments independently.

| Original data | Count |
| --- | ---: |
| Direct evanescent-source Wick contractions | 2,448 |
| Action-breaking Wick contractions | 3,384 |
| Canonical original graphs | 1,008 |
| Graphs with a hatted derivative on a physical external field | 79 |
| Graphs with a massless polynomial self-edge | 39 |
| Remaining original propagator branches | 9,340 |
| Branches capable of the rank-three pair | 94 |
| Action-breaking branches in those 94 | 80 |
| Evanescent-source branches in those 94 | 14 |
| Canonical graphs containing those branches | 51 |
| Branches excluded from this coefficient by exact word capacity | 9,246 |

The explicit external-hat derivative and massless polynomial self-edge
zeros are the original dimensional-regularization graph zeros. External
momenta here have arbitrary barred components and zero hatted components.
This is not a calculation with arbitrary dimensionally continued
external spinors or nonzero external hatted momenta.

Eight further branches have two raw words of length four. They can
support a rank-four state invariant and are outside the selected
rank-three coefficient. They are recorded in the complete word census,
not asserted to vanish.

## 3. Why length-five words cannot be dropped

The rank-three coefficient occurs in raw word-length patterns
\((3,3)\) and \((3,5)\). A length-five word contains rank-three
terms with explicit metric contractions; it cannot be treated as a
vanishing rank-five commuting-state bilinear.

The new evaluator calls the existing complete Clifford expansion on
each **entire** terminal word. It then contracts all Gaussian metric
edges and every original hatted vector edge. The resulting exact
expression is kept before its rank-three coefficient is extracted.
For the retained odd-word branches, the program additionally proves
that no other state invariant remains in this full terminal expression.
Explicit closed metric cycles retain their powers of \(d-4\).

Every excluded branch is accounted for by word parity and rank capacity.
The full census verifies that there is no unclassified closed Clifford
loop capable of changing this rank-three count. This is a coefficient
calculation in the unreduced state-tensor expression; it does not set
that state invariant, any external field, or any external spinor
component to zero.

## 4. All eight barred momentum components are independent

The original routing assigns a linear combination of \(p\) and \(v\)
to each internal line. For the polynomial calculation, the four
components of each momentum have separate formal variables. If the
original line momentum is \(a p+b v\), its coefficient list is

\[
(a,a,a,a,b,b,b,b),
\]

paired respectively with the four original unit vectors and then the
same four unit vectors again. Its vector-valued polynomial is therefore
exactly

\[
(a p_1+b v_1,\;a p_2+b v_2,\;
 a p_3+b v_3,\;a p_4+b v_4).
\]

All numerator and denominator expansions are then performed in these
eight variables by the frozen exact arithmetic engine. There are
\(\binom{10}{3}=120\) possible cubic monomials. Every generated
monomial is stored; absent coefficients are zero. No polynomial
identity is inferred from numerical momentum samples.

As a separate implementation check, three individually nonzero original
graphs, including the explicit Stage 28 witness and a hatted
action-breaking graph, are evaluated at three exact rational momentum
pairs. The polynomial result agrees entry by entry with the original
two-vector routing, which does not use the component embedding. All
Laurent/logarithm/zeta entries and every original output index are
compared. The rational values include \(1/2,-2/3,3/2,1/3\).

## 5. What is and is not subtracted

The new evaluator uses the original numerator, original directed
Majorana words, original signs and colours, exact denominator Taylor
expansion, and original scalar-moment formulas. It changes the terminal
hatted-word evaluation so that the rank-three state tensor survives.
No existing engine file is changed.

Only the raw graph scheme is executed. The inherited power-counting
filter selects total external degree three and auxiliary-mass power
zero. The new moment ledger records each surviving scalar-moment key,
its unreduced dimension power, and its complete tensor coefficient
before scalar integration or Laurent expansion. Each family's sum is
then formed on those independent moment keys.

This establishes an algebraic cancellation for the specified local
coefficient. It does not justify applying the same cancellation to
the source-subgraph counterterms. Proper forest contraction is a
different operation and requires the open tensors calculated in
[source_pole.md](source_pole.md) and
[high_rank_kite.md](high_rank_kite.md), together with the remaining
source/partner terms. A bare local Taylor identity cannot substitute
for that preparation.

## 6. Verification and replay

Each full audit has thousands of nonzero individual graph entries, so
the summed zero is not caused by an empty graph set or by removing the
state tensor:

| Source dotted indices | Nonzero individual scalar entries | Summed evanescent-source coefficient | Summed action-breaking coefficient |
| --- | ---: | ---: | ---: |
| \((\dot+,\dot+)\) | 3,136 | 0 | 0 |
| \((\dot+,\dot-)\) | 7,552 | 0 | 0 |
| \((\dot-,\dot+)\) | 7,552 | 0 | 0 |
| \((\dot-,\dot-)\) | 3,136 | 0 | 0 |

The first digit in the program's three-digit input selects an unused
barred-spinor placeholder in the field-strength slot; it is fixed to
zero. The last two digits are precisely the two dotted input indices.

The stronger pre-integration audit retains the original scalar-moment
labels and their explicit dimension powers. Its independently
reaggregated results are:

| Source dotted indices | Nonzero original graph-moment tensors | Distinct summed moment slots | Nonzero sums |
| --- | ---: | ---: | ---: |
| \((\dot+,\dot+)\) | 2,240 | 280 | 0 |
| \((\dot+,\dot-)\) | 6,976 | 656 | 0 |
| \((\dot-,\dot+)\) | 6,976 | 656 | 0 |
| \((\dot-,\dot-)\) | 2,240 | 280 | 0 |

The family label is part of every moment key. Thus each zero is checked
separately for the source defect and the action-breaking insertion,
before scalar integration, rather than only for their combined sum.
The full per-graph moment ledgers have their own deterministic compressed
audits and SHA256 values in the four `high_rank_sum_moments_*.json`
summaries. The independent reaggregation is
[high_rank_sum_moments_audit.json](high_rank_sum_moments_audit.json).

Run the complete raw polynomial replay for each dotted assignment:

```bash
python stage29/high_rank_sum.py --polynomial --dots 000 --check
python stage29/high_rank_sum.py --polynomial --dots 001 --check
python stage29/high_rank_sum.py --polynomial --dots 010 --check
python stage29/high_rank_sum.py --polynomial --dots 011 --check
python stage29/high_rank_sum_review.py --check
python stage29/high_rank_sum_package.py --check
python stage29/high_rank_sum_moments.py --dots 000 --check
python stage29/high_rank_sum_moments.py --dots 001 --check
python stage29/high_rank_sum_moments.py --dots 010 --check
python stage29/high_rank_sum_moments.py --dots 011 --check
python stage29/high_rank_sum_moments_audit.py --check
```

The raw replay compares the complete regenerated JSON byte for byte
with the decompressed audit. Packaging separately checks deterministic
gzip data, the uncompressed SHA256, all four independently computed
dotted assignments and the nonzero individual-graph controls.
