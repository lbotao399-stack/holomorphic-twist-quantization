# Complete intrinsic ordinary two-gluino contribution at order five

The two input colors remain open in the relative holomorphic derivative of the two-`b) source. This evaluation is at the fixed Euclidean SU(2) projection with input colors 1 and 2 and exterior colors 1, 2, 3, 1, 2. The first gluino stays physical; each of the four vector projections is separately replaced by the linear gluino variation with its original color. All source terms and both orientations in this intrinsic ordinary channel are included. This does not include the exterior gaugino-antifield channels, nonlinear variations, outgoing insertions, bulk breaking, or restoring counterterms.

The [lower numerator census](open-derivative-g5-gluino-pair-lower-census.md) accounts for all 216 typed lower jobs in 85 canonical geometries. The independently implemented Cartesian UV check gives exactly zero pole, consistent with finite original integrals. Dimensional reduction of all 85 lower geometries completes the lower sum: its [audit](open-derivative-g5-gluino-pair-lower-final-audit.json) checks 478 distinct master representatives. The [six-propagator calculation](open-derivative-g5-gluino-pair-upper-complete.md) covers all 104 upper typed jobs. Exact sum of the artificial pinched poles vanishes there. Both groups have zero explicit hatted finite part and no scale logarithm.

All finite values below are in literal units of `g^5/(4 pi)^2`.

| Number of original propagators | Finite amplitude |
| --- | --- |
| 3 | `-3.368605282578 - 1.025706128083 i` |
| 4 | `3.817095852749 + 0.641019281744 i` |
| 5 | `-4.484484902975 + 6.004201459199 i` |
| 6 | `-0.915086107853 - 1.435884540895 i` |
| Complete intrinsic two-gluino sum | `-4.951080440658 + 4.183630071965 i` |

The pentagon entry is the audited lower dimensional reduction minus the separately integrated triangle and box packets. The lower aggregate changes by less than `4.2e-11` between quadrature orders 23 and 29. The [direct sum of the original 16 hexagon geometries](open-derivative-g5-gluino-pair-upper-direct-comparison.json) independently agrees to 9.04e-8 without an affine pinch. The [direct pentagon sum](open-derivative-g5-gluino-pair-lower-five-radial.json) covers all 51 unpinched geometries and agrees with the separately integrated dimensional result to 3.07e-12. All four original-propagator families therefore have a direct integration check.

Adding the [three prior linear channels](open-derivative-g5-mixed-complete-finite.md), namely the ordinary pure-vector, vector-antifield and shifted-antighost contributions, gives a partial incoming sum. With the dimensional regulator `d=4-2 epsilon` and renormalization scale squared set to one, it is
`7/(3 epsilon) - 10.504247011045 + 9.431686136454 i`
in those same units. The explicit hatted finite contribution stays `293/480`. All 141 box and 81 triangle coefficients remain nonzero in the exact common scalar basis, even after adding the two-gluino channel. This quantifies the nonlocal terms still to be checked against the missing families; no locality or renormalized one-loop differential is claimed from this partial sum.

[Exact common basis](open-derivative-g5-gluino-pair-complete-exact.json) · [Numerical sums](open-derivative-g5-gluino-pair-complete-numeric.json)

Numerically evaluating the merged exact basis again gives agreement with the separately integrated sums within 1.5e-12 for the two-gluino channel and 6.9e-12 for the four-channel subtotal at quadrature order 29; see the [merged-basis replay](open-derivative-g5-gluino-pair-merged-basis-check.json).
