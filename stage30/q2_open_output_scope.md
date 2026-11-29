# Final hatted output indices and the scope of the Stage 29 zeros

The Stage 29 calculation of the three-gaugino source remains valid for
its displayed constant-spinor contraction. It does **not** calculate
the tensor with both final hatted spinor indices open.
The new ordinary source pole distinguishes these two statements.

## 1. The actual terminal operation

The relevant implementation is:

1. [high_rank_gaugino.py](../stage29/high_rank_gaugino.py) retains the
   coefficient of the state tensor named `SUM.STATE`. Its final
   `state_invariant_retained` field records that tensor explicitly.
2. [high_rank_sum.py](../stage29/high_rank_sum.py),
   `terminal_rank_three(words, edges)`, calls
   `chiral_many_chains.many_chains(words, edges)` and extracts the
   coefficient of `state_invariant(3)`.
3. [chiral_many_chains.py](../stage28/chiral_many_chains.py),
   `_many_chains`, expands every terminal word and applies
   `_state_rank_allowed` to each antisymmetric blade.
   `_contract_term` applies the same constant-spinor transpose rule
   after metric identification.

That terminal operation is explicitly the contraction of products

\[
\prod_j
(s_0^T\widehat C\Gamma^{m_{j1}}\cdots
                       \Gamma^{m_{j\ell_j}}s_0).
\tag{1}
\]

It is appropriate for the stated common constant-spinor endpoint
condition. It retains the complete original four-component barred
spinor array, every source dotted index, every colour tensor and every
barred momentum component. Those assertions do not mean that the
final hatted output indices remain free.

The proper-subgraph calculations in
[high_rank_forests.py](../stage29/high_rank_forests.py) really retain
open inner Clifford tensors until the original outer words are sewn.
The distinction is the subsequent **final** operation (1), not a claim
that those inner poles were replaced by scalar traces.

Thus the computed zero coefficient multiplying

\[
\sum_{m,n,r}
(s_0^T\widehat C\Gamma^{[mnr]}s_0)^2
\tag{2}
\]

is retained. Any inference from that result to an unrestricted final
two-spinor tensor is withdrawn.

## 2. The concrete missing tensor

The complete ordinary pair-to-two-vector triangle has a zero pole and
a nonzero finite open rank-three tensor; its all-epsilon calculation is
[q2_pair_triangle_finite.md](q2_pair_triangle_finite.md).
Sewing the original third source gaugino produces the nonzero,
properly prepared ordinary source pole
[q2_outer_source_pole.md](q2_outer_source_pole.md), equation (11).
Varying its hatted vector produces

\[
\sum_{m,n,r}
(s_0^T\widehat C\Gamma^{[mnr]}s_0)
(s_0^T\widehat C\Gamma_{[nr]})_u
(s_0^T\widehat C\Gamma_m)_v.
\tag{3}
\]

The indices \(u,v\) are the two unrestricted final hatted spinor
indices. The second and third factors are open rows. The identities

\[
s_0^T\widehat C\Gamma_m s_0=0,
\qquad
s_0^T\widehat C\Gamma_{[nr]}s_0=0
\tag{4}
\]

cannot be applied to those rows.
There are six admissible isotropic metric pairings between blades of
rank three, two and one. This exact count is independently checked in
[open_tensor_matching_review.py](open_tensor_matching_review.py).

The full tensor (3) is explicitly nonzero in the negative-Clifford
realization with three hatted directions, for an arbitrary symbolic
commuting four-component spinor. Its entire two-index array is
recorded in
[q2_open_partner_recovery.json.gz](q2_open_partner_recovery.json.gz).
Closing either output with \(s_0\) gives zero, in agreement with (4).
This is an algebraic nonzero check; no integer-dimensional value or
epsilon expansion is assigned to the original BMHV tensor.

## 3. Statements that remain distinct

| Calculation | Established result |
|---|---|
| Stage 29 final common-state contraction (2) | The displayed raw and proper-forest local coefficients vanish. |
| Full ordinary pair triangle | Its pole vanishes; its finite open kernel is nonzero. |
| Prepared ordinary source, \(\widehat V,\bar\lambda\) output | Its full quadratic pole is nonzero, with both \(p^2\) and \(p\cdot r\) terms; the complete specified finite coefficient at barred symmetric momenta is now calculated. |
| Coloured ordinary partner with two open gaugino outputs | Its original graphs and proper counterterms vanish by the corrected path and Gaussian proof in the new recovery note. |
| Supersymmetry variation of that ordinary source counterterm | The nonzero tensor (3) occurs with the exact coefficient in the new recovery note. |
| Direct open action-breaking quadratic pole | The 102-graph calculation gives the opposite of the corrected source-counterterm variation for all eight dotted assignments, including both \(p^2\) poles and the mixed-momentum pole. |
| Relevant lower-antifield/contact mixed-momentum terms | The separate original-contact packet evaluates their open zero. |
| Direct finite ordinary-source Ward comparison in tensor (3) | The separately evaluated original massless breaking and proper forests equal the source variation at every epsilon for arbitrary nonexceptional barred Euclidean momenta. |
| Other open tensor sectors and full physical finite recovery | Not determined by that specified tensor equality, the old contractions, or the massive Taylor finite coefficient. |

The exploratory `q2_source_pole_variation` all-zero draft applied (4)
to open rows and was removed. It supplies no validation or graph
count for the present open result.

That missing open coefficient is subsequently calculated directly in
[q2_open_breaking_tensor.md](q2_open_breaking_tensor.md). Its
\(p\cdot r\) simple pole cancels the corrected source-counterterm
variation, with both final indices still open. Its exact finite
massive Taylor moment is also retained. The later
[massless source calculation](q2_open_physical_finite.md) evaluates
the full ordinary-source finite coefficient at barred nonexceptional
symmetric momenta and proves cancellation of the full quadratic pole.
It does not supply the full continued finite kernel or the complete
physical source-recovery coefficient. Physical current normalization
is a further matching calculation.

The subsequent [direct massless calculation](q2_open_massless_breaking.md)
and [general barred extension](q2_general_barred_ward.md) now establish
the finite Ward equality of the original breaking and ordinary-source
variation in (3), with both output indices still open. The latter
holds at every epsilon for all Euclidean barred momenta with
\(p^2,r^2,(p+r)^2>0\). The exact boundary proof includes collinear
configurations and overlapping parameter corners. This is not a
claim about the other Clifford tensors, nonzero external hatted
momenta or the complete physical charge.
