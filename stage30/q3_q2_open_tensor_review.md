# Independent review of the open two-loop terminal and proper-segment algebra

The three reviewed functions in `q2_open_breaking_tensor.py` are
`selected_terminal`, `open_segment_contraction`, and
`normalized_contraction`. No defect was found in their stated tensor
orientation or proper-subgraph boundary handling. This review does not
recompute the complete graph census, scalar integrations, or the
reported numerical sum of 102 graphs.

## Orientation and open rows

The target is

\[
\sum_{m,n,r}
(s_0^TC_{\hat{}}\Gamma_{[mnr]}s_0)
(s_0^TC_{\hat{}}\Gamma_{[nr]})_u
(s_0^TC_{\hat{}}\Gamma_m)_v,
\]

with output 0 carrying `v` and output 1 carrying `u`.
`selected_terminal` obtains `m` from the open rank-one row and the
ordered pair `(n,r)` from the open rank-two row. The remaining sign is
the permutation of the constant rank-three blade into `(m,n,r)`.
A simultaneous dummy interchange of `n,r` changes both antisymmetric
factors and is even. No extra factor `2` or `3!` is needed; those are
already accounted for by the normalized Clifford blades.

The independent checks compare this sign with permutation-matrix
determinants for every permutation of the constant blade, both
orientations of the open rank-two row, and every ordering of the three
paths. Metric identifications that repeat an antisymmetric index are
correctly zero. An independent closed metric component supplies one
dimension factor.

Only the genuine constant/constant path can use a constant-spinor
transpose relation. With the original exact real hatted Clifford
matrices and two different constant spinor states, the review verifies
that the rank-one and rank-two constant bilinears vanish while every
corresponding open spinor row remains nonzero. The reviewed functions
retain those open rows.

## Proper-pole boundaries

`normalized_contraction` groups original consecutive inner edges.
An outer edge carrying the identity still creates a boundary, because
its empty Clifford word remains a separate outer group. Therefore the
inner pole is taken with two open inner matrices; the algorithm does
not first sew across the outer identity.

The independent examples give the following results. In this table
`N_inner` counts a metric component closed before outer sewing, while
`N_outer` counts a component closed only after the original outer
matrix connection is restored. They are bookkeeping labels for the
two stages of the pole operation, not distinct spacetime dimensions.

| Original inner matrices and outer connection | Result |
| --- | --- |
| One inner `Gamma_a Gamma_a`, followed by the open rank-one row | `-N_inner` |
| Inner `Gamma_a`, outer identity, inner `Gamma_a` | `-N_outer` |
| Inner `Gamma_a`, outer `Gamma_m`, inner `Gamma_a` | `N_outer-2` |
| Inner `Gamma_a Gamma_b`, outer `Gamma_m`, inner `Gamma_b Gamma_a` | `N_inner+N_outer^2-5N_outer+4` |
| The same rank-two inner segments separated by an outer identity | `N_inner+N_outer^2-N_outer` |

These predictions follow independently from

\[
\sum_a\Gamma_a\Gamma_m\Gamma_a
=(N-2)\Gamma_m,
\qquad
\Gamma_a\Gamma_b=\Gamma_{[ab]}-\delta_{ab}.
\]

In the fourth row, the product of the two inner scalar metric terms
gives `N_inner`. The still-open rank-two matrices give
`N_outer^2-5N_outer+4` only after sewing. Their sum at equal dimension
is `(N-2)^2`, as required by applying the first identity twice.
Taking the scalar trace before the inner pole would give a different
subtraction.

The review separately constructs an outer hatted vector joining two
inner vertices. Although both gamma nodes belong to inner vertices,
the metric edge retains its original outer-line ownership. Its
dimension factor is therefore outer. An outer Gaussian pairing gives
the same obstruction. Changing only that line ownership to inner
changes the classification to an inner dimension factor. Relabelling
every original gamma node leaves all results unchanged.

## Replay and limit

`python stage30/q3_q2_open_tensor_review.py --check`

The certificate contains 140 independent checks. It does not invoke
the author's four `algebra_checks` as its proof. The examined functions
pass the stated orientation and boundary tests. The overall two-loop
coefficient and its comparison with the outer source pole remain
separate graph and integral calculations.
