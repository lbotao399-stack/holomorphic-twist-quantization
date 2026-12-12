# Two ordinary holomorphic derivatives: the bare g^2 ghost-pair row

Use the same insertion as in the [highest-coupling calculation](TWO_DERIVATIVE_BARE.md),
`c^A partial_{+ dot+}^2 (f_{++B} + 2 i lambda_B^{ddagger -})`.
At `g^2` the exterior fields are two ordered antigluinos, with
colors `C,D` and holomorphic Fourier components `p,q`. The
Fourier convention is `partial -> i p`. The spin factor is the
determinant of the two dotted antigluino polarizations in their
listed order.

In units of `g^2/(4 pi)^2`, the coefficient of the direct color
contraction `C_{ACX} C_{BDX}`, with the repeated adjoint index
contracted in an orthonormal basis, is the spin determinant
times `-(p^2/3 + p q + q^2)`. The exchanged color contraction
`C_{ADX} C_{BCX}` has the same spin factor and exchanges
`p,q` in the polynomial. Both poles are zero.

The literal BMHV computation retains 83 candidate words. Two
operator words, indexed 9 and 11, each contribute one half of the
finite result. The words contain the ghost-gaugino mixing and two
gaugino-gluon vertices, with opposite ring orientations. Two bulk
words, indexed 60 and 63, have nonzero unprojected records but
vanish separately on the projected two-antigluino row. All other
words in this census have no retained raw entries.

An independent check uses the published two-body parameter cell
in [Section 7](../../papers/I_dr_axiomatic/sections/s08_allorders.tex).
For the derivative on the curvature, the squared shift is
`(r1 p + (r1+r2) q)^2` on the triangle
`r1,r2 >= 0, r1+r2 <= 1`. The moments of `r1^2`,
`r1 (r1+r2)`, and `(r1+r2)^2` are `1/12, 1/8, 1/4`.
The factor of four in the established two-body normalization,
the binomial factor of two on the cross term, and the negative
sign of the two Fourier derivatives give the direct polynomial
above. The [receipt](cdd0-g2-moment.json) checks the two color
tensors at the level of both their total and individual graph
word contributions.

This is a bare projected calculation. It does not choose the
additional relative order-two finite pair term or identify the
renormalized Ward variation. The lower engine was also run on
the one-derivative `g^3` control: all 72 operator and 112 bulk
records agreed with the existing census.

```sh
OPENBLAS_NUM_THREADS=1 python stage40/ghost/graphs_two_derivatives_lower.py 2 stage40/ghost/cdd0-g2.json --directions 0 0
python stage40/ghost/sum_two_derivative_cuts.py stage40/ghost/cdd0-g2.json stage40/ghost/cdd0-g2-sum.json
python stage40/ghost/check_two_derivative_g2_moment.py stage40/ghost/cdd0-g2.json \
  stage40/ghost/cdd0-g2-sum.json stage40/ghost/cdd0-g2-moment.json
```
