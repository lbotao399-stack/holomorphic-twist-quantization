# Contracted bb at g³: ordinary mixed gauge-ghost source partners

This is the ordinary **source** part of the mixed off-shell Ward
identity, calculated separately from the direct marked packet. Use
pure Majorana BMHV SYM, shifted Feynman gauge, and the contracted
product of `b_A = -(bar f_{++,A} + 2 i t lambda_A^{‡-})/4`.
The exterior slots in order are gauge ghost, minus gluino antifield,
and vector, with SU(2) colors (1,2,3). Momenta are
`p=(0,1,2,0)`, `q=(0,1,0,1)`, `r=(2,-1,1,2)` respectively and the
vector polarization is `(1,1,1,1)`. The insertion takes momentum
`-p-q-r`; the Gram determinant of the three momenta is 85.
The receipts use signed source-engine units, with the conversion
to the literal source of `+1/4` on this row.

## Three-field source partners

Five linear substitutions are generated, with source and gauge
antifield vertices counted separately:

| Ordinary source legs (ordered by the final exterior slots) | Substitution |
| --- | --- |
| Vector, minus gluino antifield, vector | First vector varied longitudinally into the gauge ghost |
| Gauge ghost, vector antifield, vector | Middle slot varied by the linear rigid curvature |
| Gauge ghost, minus gluino antifield, gluino | Last slot varied by the linear rigid curvature |
| Gauge ghost, minus gluino antifield, vector antifield | Last slot varied by the linear vector Euler operator |
| Gauge ghost, minus gluino antifield, antighost | Last slot varied into the vector divergence |

The signs include the preceding odd gauge ghost on variations of
the gluino, vector antifield and antighost. The two exterior
antifield species are kept explicit until the substitution. An
ordinary exterior auxiliary antifield at zero rigid degree has no
source-connected primitive cycle: its only possible linear rigid
sewing would need an auxiliary partner. Ordered term-level
enumeration keeps the two-curvature source, the original minus
antifield from the source, and gauge/rigid vertices as indicated
in the receipts. No diagram was fitted to the marked result.

All three scalar box coefficients cancel in the resulting five-row
sum. Of the six potential triangle coefficients, one cancels at this
stage. The upper pole, in units of `1/epsilon`, is `-6-18i`.
The explicit evanescent finite term is `-1/2-3i/2`. Both are
computed at the numerator level with the dimensional split;
the independent routed reduction also reproduces the pole.

## Two-field source partners

The direct two-field graphs are sewn onto the nonlinear gauge vector
variation, nonlinear gauge gluino-antifield variation, and nonlinear
rigid vector-antifield variation. Their pole coefficients are
`24-8i`, `-16+32i`, and zero, respectively. Those three rows cancel
the upper scalar triangles supported on
`(q,p+r,-p-q-r)`, `(r,p+q,-p-q-r)`, and
`(p,q+r,-p-q-r)`, respectively, without using the marked result.

The source subtotal still has the pole `2+6i`, and two scalar
triangles with squared separations `(2,5,9)` and `(5,10,17)`.
The associated finite logs are left in the exact receipt. These
are targets for the separately calculated bulk brackets, not
removable by discarding nonlocal terms. The source subtotal
is not the renormalized mixed Ward amplitude or full `s_1(bb)`.

## Replay

From the repository root:

    replay_dir=$(mktemp -d)
    python research/physical-vector-sector-20261202/prepare-bmhv-g2-fields-replay.py "$replay_dir"
    OPENBLAS_NUM_THREADS=1 python "$replay_dir/stage36/ch3_2_3_5/check-bb-g3-ordinary-mixed-ghost-antifield-upper.py"
    OPENBLAS_NUM_THREADS=1 python "$replay_dir/stage36/ch3_2_3_5/check-bb-g3-ordinary-mixed-ghost-antifield-lower.py"

[Upper receipt](out/bb-g3-ordinary-mixed-ghost-antifield-upper.json) ·
[Lower and source subtotal receipt](out/bb-g3-ordinary-mixed-ghost-antifield-lower.json)
