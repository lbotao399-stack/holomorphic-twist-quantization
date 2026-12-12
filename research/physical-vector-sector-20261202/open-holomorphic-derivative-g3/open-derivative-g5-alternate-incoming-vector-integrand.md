# The incoming pure-vector integrand does not scale with its UV color tensor

Use the literal relative insertion
`(nabla_{+ dot 1} b)_A b_B - b_A (nabla_{+ dot 1} b)_B`,
with `b_A = -(bar f_{++,A} + 2 i lambda_A^{ddagger -})/4`,
at the original fixed exterior momenta and polarizations. For the
ordinary pure-vector incoming lower cycles, change the physical
color tuple from `(1,2; 1,2,3,1,2)` to `(2,3; 1,1,1,2,2)`.
The separately computed tree and integrated UV pole both scale by
`-6`. This does **not** give the raw integrand at the second color.

For the connection word of source order three and one quartic
Yang–Mills vertex, use the ordered shifts
`[(0,0,0,0),(0,2,0,3)]`. In signed curvature-source normalization,
the constant barred numerator coefficient is `-8` at the original
color and `20 - 8i` at the alternate color, not `48`.
The [ungrouped Wick check](g5-alternate-vector-selected-wick.json)
reproduces that alternate route and an independent cubic/quartic
triangle route, including both raw and UV checks. In the
[27-word pointwise comparison](g5-alternate-vector-raw.json), all
25 nonempty words have at least one differing raw coefficient
after attempting tree rescaling.

This rules out rescaling the historical integrand to avoid
recomputing the barred finite contribution. It does not rule out
accidental proportionality after integrating and summing, and does
not include the incoming six-line word, mixed source channels,
bulk, outgoing, or counterterms.
