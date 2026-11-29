# The quadratic two-loop term of the three-gaugino source

**Terminal output scope.** The calculation below evaluates the stated
rank-three constant-state invariant. The terminal reducer closes the
hatted output rows against the fixed source state; its original
\(4\times4\) output array retains barred spinor indices. Inner
counterterms are kept open before sewing, but the final zero does
not imply a zero tensor with both output hatted spinor indices open.
The [Stage 30 ordinary open source calculation](../stage30/q2_outer_source_pole.md)
exhibits a nonzero tensor outside that terminal contraction.

For the original pure gauge-multiplet source

\[
\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
\bar\lambda^E_{\dot e}
\longrightarrow \Lambda^C_c(p),\Lambda^D_d(v),
\qquad g^3,
\]

the complete mass-independent local Taylor coefficient of total barred
momentum degree **two**, multiplying

\[
\sum_{m,n,r}
 (s_0^T\widehat C\Gamma^{[mnr]}s_0)^2,
\]

is zero in the raw graph sum and in each strict open-tensor proper-forest
sum separately. Both zeros hold before the remaining scalar integrations
are performed. All eight source dotted-index assignments, all original
output spinor entries, every original colour tensor and all eight barred
momentum components are retained.

The displayed state tensor is not assigned a continuation, an integer
dimension value or an epsilon expansion. This calculation is the leading
\(g^3\) local coefficient in the original gauge-multiplet vertex pool.
It does not supply the finite source/charge matching required for the
complete restored physical \(Q_2\), arbitrary differentiated sources,
chiral-matter corrections, or the full nonlocal amplitude.

## 1. Complete original graph and word census

The source defect has no direct terms in this channel. The calculated
family is the original action-breaking insertion

\[
[\Delta^{(0)}\otimes
\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
\bar\lambda^E_{\dot e}]\cdot\Gamma^{(2)}.
\]

Its source-first sign is \(-1\). Original Wick signs, charge-conjugation
word reversals and repeated-vertex factorials are all retained separately
by the frozen graph engine. No new Majorana contraction convention is
introduced.

| Original data, for each dotted assignment | Count |
| --- | ---: |
| Action-breaking Wick contractions | 11,520 |
| Original vertex jobs | 96 |
| Canonical original graphs | 1,440 |
| Original propagator branches | 23,040 |
| Branches with the selected rank-three capacity | 432 |
| Canonical graphs containing those branches | 216 |
| Nonempty word lengths \((3,3)\) | 372 |
| Nonempty word lengths \((3,5)\) | 24 |
| Nonempty word lengths \((2,3,3)\) | 36 |

The remaining 22,608 branches are excluded from this particular state
coefficient by exact ordered-word capacity. The full word census also
records 48 branches with word lengths \((4,4)\); the selected
rank-three calculation does not silently discard their separate state
sector. Their independent original-chirality audit belongs to
[high_rank_gaugino_census.py](high_rank_gaugino_census.py).

The external degree is two throughout. The field-strength source's
degree-three selector is never reused for this source.

## 2. The third even chain is retained

Unlike the field-strength source, the three-gaugino source has an
additional possible ordered chain of length two. At the terminal stage,
the complete open identity

\[
\Gamma_m\Gamma_n=-\widehat g_{mn}\,1+\Gamma_{[mn]}
\]

contains a scalar term. Thus an even chain beside two length-three
chains can contribute to the rank-three state coefficient. Dropping
the even chain would remove real individual graph terms.

The new calculation keeps all three chains. It expands the complete
inner Clifford segments, retains every antisymmetric rank through the
open pole operation, and sews the original outer words afterwards. The
same strictly reviewed implementation as
[high_rank_forests.py](high_rank_forests.py) performs this operation;
its algebra is unchanged. In particular, a third-chain scalar metric
component closed before sewing is distinguished from a dimension factor
created by the outer contraction.

For dotted assignment \((\dot+,\dot+,\dot-)\), the raw ledger
contains 960 nonzero individual graph-moment tensors carrying one
explicit power of \(d-4\), in addition to 7,136 with power zero.
The proper-forest ledger contains 128 nonzero tensors carrying one
outer power of \(d-4\), in addition to 2,496 with power zero.
These terms are retained and cancel in the complete sums. The result
is not obtained by setting an evanescent dimension factor to zero.

## 3. Every proper cycle and forest boundary is checked

All 216 selected graphs have theta topology. The independent original
path audit checks:

| Original boundary data | Count |
| --- | ---: |
| Graph/proper-subgraph combinations | 432 |
| Complete open spinor paths, including identity edges | 2,592 |
| Hatted-vector ownership cases | 336 |
| Source graph-metadata comparisons over all eight dotted assignments | 16 |

No inner gamma segment is interrupted by an outer edge, including an
edge with zero hatted word length. No outer hatted-vector line has both
endpoints incorrectly classified as inner vertices.

The implemented \(ab\) and \(bc\) cycles overlap and are subtracted
separately. For all 216 omitted \(ac\) cycles, the original routing
shows that contraction leaves one massless, externally unshifted bridge
with both endpoints on the contracted vertex. Its locally sewn cograph
is a scaleless polynomial tadpole. Thus its absence from the nonzero
forest list is checked from the original graph.

All denominator hatted scalar products and their line ownership are
retained. The inner pole selector is strictly the negative-epsilon-power
part of the complete open tensor. Every complementary inner/outer
auxiliary-mass power pair with total zero is kept. Finite internal
dimension residues are not added as an unmatched source-restoration
prescription.

## 4. Exact cancellations before scalar integration

For raw graphs the ledger retains the original two-loop scalar-moment
label and formal dimension power. For each proper forest it retains the
exact inner pole residue, outer scalar-moment label, outer dimension
power and complementary mass powers. Original colours, complete output
spinor tensors, momentum monomials and forest placements remain separate.

| Source dotted indices | Nonzero raw graph-moment tensors | Raw moment slots | Nonzero forest graph-moment tensors | Forest moment slots |
| --- | ---: | ---: | ---: | ---: |
| \((\dot+,\dot+,\dot+)\) | 3,360 | 420 | 1,344 | 168 |
| \((\dot+,\dot+,\dot-)\) | 8,096 | 796 | 2,624 | 216 |
| \((\dot+,\dot-,\dot+)\) | 8,096 | 796 | 2,624 | 216 |
| \((\dot+,\dot-,\dot-)\) | 8,096 | 796 | 2,624 | 216 |
| \((\dot-,\dot+,\dot+)\) | 8,096 | 796 | 2,624 | 216 |
| \((\dot-,\dot+,\dot-)\) | 8,096 | 796 | 2,624 | 216 |
| \((\dot-,\dot-,\dot+)\) | 8,096 | 796 | 2,624 | 216 |
| \((\dot-,\dot-,\dot-)\) | 3,360 | 420 | 1,344 | 168 |

Every summed slot in the table is zero. The \(ab\) and \(bc\) forest
placements cancel separately. Because the scalar integrals remain
unevaluated in these identities, the cancellation is independent of any
finite Laurent truncation of those integrals.

The eight barred momentum components are independent polynomial
variables. Every generated quadratic monomial is retained. This is a
polynomial identity, not an extrapolation from numerical momenta.

## 5. Independent nonzero witness and pole locality

For the original kite orbit already integrated in
[high_rank_kite.md](high_rank_kite.md), the complete prepared pole is

\[
\frac{i g^3}{(16\pi^2)^2}
\epsilon^{\dot b\dot e}\delta_{AD}
\sum_{x,y,z}F_{Bxy}F_{Cxz}F_{Eyz}\,p^2\,
\Lambda_-^C\bar\lambda^D_{\dot a}
\sum_{m,n,r}(s_0^T\widehat C\Gamma^{[mnr]}s_0)^2
\left(\frac{1}{48\epsilon^2}-\frac{1}{72\epsilon}\right).
\]

The original field and structure-constant conventions are unchanged.
This individual orbit is nonzero. Its two pole coefficients are checked
against the independent massless analytic integral as full momentum
polynomials for all eight source dotted assignments and all 16 original
output entries: 256 comparisons.

The complete prepared pole of every individual original graph is also
checked for absence of the auxiliary-mass logarithm, before any graph
sum: 1,728 graph/dotted-assignment cases. This check detects a missing
proper-forest subtraction even though the final family sum is zero.

As a separate implementation check, three nonzero graphs are evaluated
at two exact rational momentum pairs through the original two-vector
routing. Their complete raw and forest Laurent tensors agree with the
eight-variable polynomial output entry by entry.

## 6. Files and replay

The eight deterministic compressed audits preserve every original graph,
its complete Laurent tensor, its raw moment ledger and its proper-forest
moment ledger. The summary and hashes are in
[high_rank_gaugino_checks.json](high_rank_gaugino_checks.json). The
complete original-path audit is
[high_rank_gaugino_boundary.json.gz](high_rank_gaugino_boundary.json.gz).

```bash
python stage29/high_rank_gaugino.py --boundary --check
python stage29/high_rank_gaugino.py --dots 000 --check
python stage29/high_rank_gaugino.py --dots 001 --check
python stage29/high_rank_gaugino.py --dots 010 --check
python stage29/high_rank_gaugino.py --dots 011 --check
python stage29/high_rank_gaugino.py --dots 100 --check
python stage29/high_rank_gaugino.py --dots 101 --check
python stage29/high_rank_gaugino.py --dots 110 --check
python stage29/high_rank_gaugino.py --dots 111 --check
python stage29/high_rank_gaugino_checks.py --check
```

Each regeneration compares the entire deterministic compressed audit
byte for byte. The exact scalar and moment sums are then independently
reaggregated, with the physical spinor and colour entries left intact.
