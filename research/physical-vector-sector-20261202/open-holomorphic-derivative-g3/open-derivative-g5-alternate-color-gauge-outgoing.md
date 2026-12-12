# Complete outgoing gauge and ghost packet at the alternate SU(2) color

The literal source is
`(nabla_{+ dot 1} b)_A b_B - b_A (nabla_{+ dot 1} b)_B`,
with `b_A = -(bar f_{++,A} + 2 i lambda_A^{ddagger -})/4`.
Keep the original off-shell kinematics and polarizations and fix
the colors to `(2,3; 1,1,1,2,2)` in source, exterior gluino,
then four exterior vector order. All coefficients below use
`g^5/(4 pi)^2`, before the outgoing Ward minus sign.

The gauge and ghost Wick contraction covers all 50 ordered
words and 322 reduced routes. In the common scalar basis its
barred finite part has 71 boxes, 62 triangles and the scale
logarithm. The exact pole and explicit hatted coefficients are
`17/12` and `-5/6`, respectively. At unit squared subtraction
scale the combined finite gauge and ghost packet has numerical
value `2.99539128688513 + 2.20045324802813 i`. The
[exact coefficients](g5-ordinary-outgoing-gauge-color-contrast-summary.json)
are the input for later Ward assembly, not this decimal.

Adding the separately evaluated
[rigid outgoing packet](open-derivative-g5-alternate-color-rigid-outgoing.md)
gives the catalogued outgoing sum in this fixed field projection:

| Outgoing contribution | Pole coefficient | Explicit hatted term | Finite value at unit squared scale |
| --- | ---: | ---: | ---: |
| Rigid | -15/4 | -7/6 | 12.1593442196314 + 5.8223607226374 i |
| Gauge and ghost | 17/12 | -5/6 | 2.9953912868851 + 2.2004532480281 i |
| Sum | -7/3 | -2 | 15.1547355065166 + 8.0228139706656 i |

The pole and explicit hatted entries agree with the independent
angular and simplex bank in all
[100 word-level comparisons](g5-ordinary-outgoing-gauge-color-contrast-uv.json).
The [affine reversal check](g5-ordinary-outgoing-gauge-color-contrast-reflection.json)
compares all 25 reversal pairs, 161 route pairs and 33,757 original
The Laurent reducer also reports 28 triangle-route and 124 box-route cut checks.
numerator monomials. The SHA-256 digests of the direct Wick output
and reduced output are, respectively,
`772a60243b05abf865fe4fc81baddc08cb1751fa5a28954dc2486fb0ea54fb9b`
and `c8c7ac58a417ced2d3bf76502788ff58395cf426622350b031ce04dbc584200a`.

This does not prove absence of additional nonlinear outgoing partners,
or evaluate the alternate incoming and bulk Ward
amplitudes or their finite counterterms. No marked or twisted
amplitude is an input to this calculation.

An independent [direct simplex integration check](g5-ordinary-outgoing-gauge-color-contrast-direct.json)
compares six representative original tensor-numerator routes,
including a repeated-propagator route with five distinct shifts.
It uses neither affine denominator reductions nor scalar recurrence
relations. The maximum absolute finite discrepancy is `2.948e-8`
for the bubble and `8.377e-14` across the other routes.
