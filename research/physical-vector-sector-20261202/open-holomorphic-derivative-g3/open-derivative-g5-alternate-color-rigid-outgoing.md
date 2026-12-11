# Rigid outgoing finite amplitude at an alternate SU(2) color

The source is the literal relative derivative
`(nabla_{+ dot 1} b)_A b_B - b_A (nabla_{+ dot 1} b)_B`,
where `b_A = -(bar f_{++,A} + 2 i lambda_A^{ddagger -})/4`.
The physical colors are `(2,3; 1,1,1,2,2)`, in the order of
the two source colors, then the exterior gluino and four vectors.
The off-shell momenta and polarizations are unchanged from the
original order-five test.

All 33 rigid outgoing words were re-contracted with these colors
pinned. The [check against the earlier color tensor](g5-ordinary-outgoing-rigid-color-contrast-uv.json)
passes all 66 coefficient comparisons between the independently
calculated angular and raw-numerator residues. Exact reduction of
245 routed terms leaves 84 scalar boxes, 68 scalar triangles and
the scale logarithm. Before applying the outgoing Ward sign,
the pole is `-15/4` and the explicit hatted finite term is
`-7/6`. The full value of this single outgoing contribution at
unit squared renormalization scale is
`12.1593442196314 + 5.8223607226374 i`; the
[exact scalar coefficients](g5-ordinary-outgoing-rigid-color-contrast-summary.json)
are used for any later Ward assembly, not the displayed decimal.
All amplitudes use literal `g^5/(4 pi)^2`.

The [direct parameter checks](g5-ordinary-outgoing-rigid-color-contrast-direct.json)
integrate representative original tensor-numerator bubbles,
triangles, boxes and pentagons without affine denominator or
scalar master reductions. All seven comparisons pass: the
largest absolute finite discrepancy is `5.314e-8` (bubble), and
the largest for triangles, boxes and pentagons is `4.175e-13`.
The full raw and reduced outputs can be
recreated by the selected-color Wick and reduction commands. Their
SHA-256 digests are respectively
`34206316179afd60328071730d797552aadb6641c156a5092d58006d0df12289`
and
`355ff2c424db00a688edf78e75703087bccdc170f659704d0b46c7a401496c89`.

This does not close even the full finite field projection at the
alternate color. Its gauge outgoing and the other ordinary
incoming and bulk finite amplitudes, together with finite
counterterms, are separate. No marked value has been used as an
input for this outgoing result.
