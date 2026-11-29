# The proper open-tensor forests of the cubic rank-three coefficient

The complete **strict pole subtraction of the proper subgraphs** has now
been calculated for the same original gauge-multiplet source family as
[high_rank_sum.md](high_rank_sum.md):

\[
\mathfrak f^A\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}
\longrightarrow \Lambda^C_c(p),V^D_\nu(v),
\qquad g^3,
\]

at total barred external momentum degree three and auxiliary-mass power
zero. The coefficient of the retained terminal state tensor

\[
\sum_{a,b,m}
 (s_0^T\widehat C\Gamma^{[abm]}s_0)^2
\]

vanishes in **each proper-forest placement and each original family
separately**. The cancellation occurs after the inner open pole is
extracted and before the remaining one-loop scalar integral is evaluated.
It is an exact identity for all four source dotted-index assignments,
every original external spinor/vector entry, every original colour tensor,
and all eight independent barred components of \(p,v\).

Together with the already checked raw moment identity, this establishes
zero for the strictly prepared rank-three coefficient of this local
Taylor term. It does not identify the complete restored \(Q_2\): finite
source/charge restoration, other state invariants, other external
channels, chiral-matter insertions, and other powers of the coupling
remain separate calculations. No continuation or limiting value is
assigned to the displayed state tensor.

## 1. The subtraction is performed on the open inner tensor

An open Clifford tensor cannot be replaced by its terminal scalar before
the pole is selected. For example, the ordered outer sewing

\[
\sum_a\Gamma_a\Gamma^{[bcd]}\Gamma_a
 =(d-4-6)\Gamma^{[bcd]}
\]

contains a dimension factor generated only by that sewing. It cannot be
classified as an internal factor of the counterterm
\(\epsilon^{-1}\sum_a\Gamma_a\otimes\Gamma_a\).
The original-path audit also includes outer edges carrying the hatted
identity, because an identity edge still separates two open inner
segments.

The new implementation therefore performs the following exact operations:

1. It follows the original directed Majorana paths, with all vertex and
   propagator ownership retained, including edges with zero hatted word
   length.
2. On each path it expands the contiguous **inner** gamma segment into
   its full antisymmetric Clifford tensor. Every inner rank is retained.
3. It counts only metric components already closed at this open stage.
   Inner blades and outer gamma letters are still index endpoints and
   cannot produce an internal dimension factor.
4. It selects the strict pole of the inner scalar coefficient, including
   the dimension factors closed in step 3.
5. It sews the complete inner blade between its original outer words.
   Dimension factors produced at this stage belong to the outer
   contraction. The rank-three state tensor is kept explicitly.

The code stores steps 4 and 5 in a bilinear form: an internal dimension
power labels the open pole operation, and an independent outer dimension
power labels the sewn cograph. Thus computing a terminal coefficient for
the ledger never moves an outer dimension factor through the pole
selector.

For the one-loop inner ultraviolet pole, strict subtraction uses

\[
K\!\left[
 (-2\epsilon)^j
 \left(\frac{r_{-1}}{\epsilon}+r_0+r_1\epsilon+\cdots\right)
\right]
=
\begin{cases}
 r_{-1}/\epsilon,&j=0,\\
 0,&j\geq1.
\end{cases}
\]

Here \(j\) counts only closed internal metric components, \(r_{-1}\)
is the complete open-tensor scalar residue, and \(K\) selects negative
epsilon powers. These are intermediate coefficient labels, not a choice
of state-tensor continuation. The original loop normalization of the
frozen dimensional-regularization engine is retained.

In particular, the open rank-two source tensor is not discarded:

\[
\sum_{m,n}\Gamma_m\Gamma_n\otimes\Gamma_n\Gamma_m
 =(d-4)\,1\otimes1
   -\sum_{m,n}\Gamma^{[mn]}\otimes\Gamma_{[mn]}.
\]

Its rank-two term contributes to a rank-three state contraction after
the remaining gamma matrices are sewn. The six new exact dimension
controls test this contribution, internal versus outer metric loops,
outer Gaussian pairings on inner-owned denominator nodes, and rejection
of interrupted inner gamma segments.

## 2. The original boundary conditions are checked, not assumed

[high_rank_forests_boundary.py](high_rank_forests_boundary.py) checks
the original paths before the calculation can run. Its certificate
contains 504 checks:

| Original data | Checked count |
| --- | ---: |
| Canonical graphs carrying the selected coefficient | 51 |
| Original rank-three-capable branches | 94 |
| Graph/proper-subgraph combinations | 102 |
| Complete original open spinor paths | 376 |
| Hatted vector lines inside a proper subgraph | 39 |
| Hatted vector lines outside a proper subgraph | 23 |
| Length-five path/forest combinations | 8 |

No two inner gamma-bearing edges are separated by an outer edge, even an
outer identity edge. No outer hatted vector line has both endpoints
incorrectly tagged as inner vertices. These facts are verified for this
graph family. They do not make a node-ownership rule valid for arbitrary
graphs.

The original word-capacity census remains applicable to proper forests:
reducing and sewing an original open subgraph cannot increase the
available ordered Clifford word ranks. The \((3,5)\) branches are
included in full. The eight \((4,4)\) branches belonging to a different
state invariant remain outside this selected coefficient.

## 3. All proper one-loop cycles are accounted for

Every selected graph has theta topology. The two implemented forest
placements are the original \(ab\) and \(bc\) cycles. They overlap
and cannot occur together in a forest.

The third cycle, \(ac\), is not asserted to be absent. For each of the
51 original graphs, the new certificate checks that its contraction
leaves precisely one massless bridge with both endpoints on the
contracted vertex and no external momentum shift. Its cograph is
therefore an integral of a polynomial in the loop momentum divided by
one massless propagator. It is a scaleless tadpole in dimensional
regularization, also with the open tensor counterterm retained.

The original denominator expansion includes both
\(\widehat k\cdot\widehat q\) and \(\widehat q^2\) terms, with
their original line ownership. Gaussian pairings of the outer momentum
are marked outer even when both nodes belong to an inner denominator.
This prevents an outer contraction from being moved into the inner pole
operation.

Every inner/outer auxiliary-mass power pair whose sum is zero is retained
by the inherited exact integral bookkeeping. The calculation does not
assume each power separately vanishes. After individual-graph
aggregation, the nonzero stored moment tensors in this selected
coefficient have mass-power pair \((0,0)\).

## 4. Exact sums before the remaining scalar integration

The original graph counts, signs, Majorana word ordering and colour
factors are those in the frozen raw packet. The two families remain
separate:

\[
[E_{\mathfrak f^A\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}}]
 \cdot\Gamma^{(2)},
\qquad
[\Delta^{(0)}\otimes
 \mathfrak f^A\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}]
 \cdot\Gamma^{(2)}.
\]

For each graph, the exact inner pole coefficient is combined with the
unintegrated outer scalar-moment label, outer dimension power, inner pole
order and complementary mass powers. The stored coefficient is the
complete original spinor/vector tensor. Distinct colours, momentum
monomials, original families and forest placements are never combined.

| Source dotted indices | Nonzero individual graph/outer-moment tensors | Distinct summed outer-moment slots | Nonzero sums |
| --- | ---: | ---: | ---: |
| \((\dot+,\dot+)\) | 896 | 112 | 0 |
| \((\dot+,\dot-)\) | 2,176 | 160 | 0 |
| \((\dot-,\dot+)\) | 2,176 | 160 | 0 |
| \((\dot-,\dot-)\) | 896 | 112 | 0 |

The nonzero graph-moment inputs are in the action-breaking family. Its
\(ab\) and \(bc\) sums each vanish. In the evanescent-source family,
each stored individual graph/forest moment coefficient already vanishes.
The exact residue ledger therefore proves the zero independently of how
far the remaining one-loop Laurent series is expanded.

The implementation also evaluates the scalar integrals. Combining each
individual graph with its frozen raw counterpart checks locality:
every pole coefficient is free of the auxiliary-mass logarithm. All 204
graph/dotted-assignment polynomial cases pass this check. This test is
performed before the final graph sum, which would otherwise conceal a
missing-forest logarithm.

## 5. Finite source restoration remains distinct

The older engine's optional source prescription also selects finite terms
arising from an explicit internal dimension factor times a one-loop pole.
For one such factor this is

\[
\left[(-2\epsilon)\frac{r_{-1}}{\epsilon}\right]_{epsilon^0}
 =-2r_{-1}.
\]

That operation is not strict minimal subtraction of the open tensor.
The new program exposes it as `finite_internal_only` for a separate
diagnostic. No source/charge matching calculation for the full
\(\mathfrak f\bar\lambda^2\) sector is supplied by choosing this
option. The result stated here uses only `strict_ms`.

The cancellation of the strictly prepared coefficient consequently does
not establish that every possible finite restoring insertion has zero
rank-three coefficient. It also does not remove the independent
rank-four state sector or identify the full nonlocal two-loop amplitude.

## 6. Replay and independent checks

The four full polynomial audits are deterministic gzip files, including
every individual original graph tensor and post-pole outer-moment ledger.
Their hashes and exact reaggregations are recorded in
[high_rank_forests_checks.json](high_rank_forests_checks.json).

```bash
python stage29/high_rank_forests_boundary.py --check
python stage29/high_rank_forests.py --polynomial --dots 000 --check
python stage29/high_rank_forests.py --polynomial --dots 001 --check
python stage29/high_rank_forests.py --polynomial --dots 010 --check
python stage29/high_rank_forests.py --polynomial --dots 011 --check
python stage29/high_rank_forests_checks.py --check
```

The polynomial checks include exact comparisons with the original
two-vector routing on three individually nonzero graphs, including the
previously integrated original kite orbit, at two unrelated rational
momentum pairs. Every forest placement, colour, original output index,
epsilon coefficient and logarithmic/zeta term is compared.

The original witness's two open triangle poles are also independently
derived in [high_rank_kite.md](high_rank_kite.md). Its individual forest
contributions are nonzero; their cancellation appears only after the
complete original graph sums calculated here.

[high_rank_forests_review.py](high_rank_forests_review.py) independently
matches that witness's complete prepared poles to the separate massless
analytic kite. In its literal original colour and orbit normalization,
the coefficient is

\[
\frac{i g^3}{(16\pi^2)^2}
\epsilon^{\dot b\dot e}\delta_{AD}
\sum_{x,y,z}F_{Bxy}F_{Cxz}F_{Eyz}\,p^2\,
\Lambda_-^C\mathfrak f^D_{\rm lin}(v)
\sum_{a,b,m}(s_0^T\widehat C\Gamma^{[abm]}s_0)^2
\left(\frac{1}{48\epsilon^2}-\frac{1}{72\epsilon}\right).
\]

The field and structure-constant conventions are those of the original
witness note. This equality is checked as a polynomial for all four source dotted assignments, all
16 original output tensor entries and both pole orders: 128 exact
comparisons. No finite massive-Taylor coefficient is equated to a finite
massless nonexceptional integral by this pole check.
