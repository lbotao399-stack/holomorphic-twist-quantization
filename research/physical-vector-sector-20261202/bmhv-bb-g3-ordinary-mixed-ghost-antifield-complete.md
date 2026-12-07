# Contracted bb at g³: ordinary and marked mixed Ward amplitudes agree

This completes the ordinary-versus-marked comparison for the
specified single rank-three off-shell probe of the mixed gauge
ghost, minus gluino antifield, and vector channel. It does not
claim the complete ordinary tensor at arbitrary momenta, the
open-color input source, or all one-loop observables.

Use the [source convention and momenta from the source calculation](bmhv-bb-g3-ordinary-mixed-ghost-antifield-sources.md).
Keep the single commuting rigid ghost `t`, take the exterior
SU(2) colors (1,2,3), and set the vector polarization to (1,1,1,1).
The three momenta have Gram determinant 85. The ordinary source
subtotal was computed before the ordinary bulk brackets. The
bulk integration does not read the marked receipt.

## Bulk sewing

The original minus antifield of the tree is a spectator in the
first and last rows below. They differentiate the tree vector and
sew it to the cubic or quadratic bulk gauge variation. Conversely,
the tree vector is a spectator in the middle three rows. The
joined gluino derivative is taken on the ordinary gauge
gluino-antifield vertex in the second row. The joined vector
antifield is the anchor in the third and fourth rows, with the
rigid curvature or a gauge vertex plus quadratic mixing,
respectively. The rigid ghost appears exactly once in every row.
The BV derivative with respect to the joined vector antifield and
the one with respect to the joined gluino have opposite action
signs. The cubic minus-spectator row has in addition the odd
exterior color permutation (2,1,3). The color order (3,1,2) in
the vector-spectator rows is even.

| Signed bulk packet | Pole coefficient | Explicit evanescent finite term |
| --- | ---: | ---: |
| Minus spectator, cubic gauge vector | -3+i | 3/2-i/2 |
| Vector spectator, cubic gauge gluino | 2-4i | -1+2i |
| Vector spectator, rigid curvature antifield | 0 | 0 |
| Vector spectator, gauge antifield and mixing | 0 | 0 |
| Minus spectator, quadratic gauge vector | -1-3i | 0 |
| Total | -2-6i | 1/2+3i/2 |

The outgoing vector-spectator triangle cancels the source
triangle with squared separations (2,5,9); the minus-spectator
cubic triangle cancels the source triangle (5,10,17). After
assembly every scalar box, scalar triangle, scale logarithm
and pole coefficient is zero. The explicit evanescent finite
terms cancel too: the source has -1/2-3i/2 and the bulk
has +1/2+3i/2. What survives in signed engine units is the
ordinary barred finite rational term 1/6+i/2. Converting
to the literal operator gives
[
 rac{1+3i}{24}rac{t g^3}{(4pi)^2}.
]
Only after the ordinary sum is obtained is it compared with the
[direct marked result](bmhv-bb-g3-marked-mixed-ghost-antifield.md)
at the same external point and normalization. The comparison is exact.

## Replay

From the repository root:

    replay_dir=$(mktemp -d)
    python research/physical-vector-sector-20261202/prepare-bmhv-g2-fields-replay.py "$replay_dir"
    for part in upper lower bulk; do
        OPENBLAS_NUM_THREADS=1 python "$replay_dir/stage36/ch3_2_3_5/check-bb-g3-ordinary-mixed-ghost-antifield-$part.py"
    done

[Bulk and complete Ward receipt](out/bb-g3-ordinary-mixed-ghost-antifield-bulk.json)
