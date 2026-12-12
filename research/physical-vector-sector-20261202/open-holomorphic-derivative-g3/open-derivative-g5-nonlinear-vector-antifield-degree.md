# The cubic exterior vector-antifield sewing has no UV pole

This is an ordinary one-loop BMHV contribution to the relative
open-color insertion
`(nabla_{+ dot 1} b)_A b_B - b_A (nabla_{+ dot 1} b)_B`,
with `b_A = -(bar f_{++,A} + 2 i lambda_A^{ddagger -})/4`.
Only the nonlinear incoming source graph with one vector antifield
sewn to the cubic Yang--Mills Euler derivative is considered here.
The contracted exterior pair adds one coupling, so its loop has
effective order four when the full term is order five.

Let `m` be the number of effective exterior legs of this loop. The
fixed loop vertices in addition to the operator are the vector-antifield
vertex, one Majorana--vector vertex and the degree-zero
Majorana--antighost mixing. Write `p` for the operator's coupling
degree, `q` for the number of additional quartic vertices, and `r`
for the number of additional cubic vertices. The coupling degree is
`m = p + 2 + 2 q + r`, and the loop has `N = 4 + q + r`
propagators. If `a` of the additional cubics are Majorana--vector
vertices, the loop has exactly `1 + a` Majorana numerator factors:
count the Majorana ends at both the mixing and cubic vertices and
remove the single exterior Majorana end. At most `r - a` other cubics
supply one explicit momentum each. The operator supplies at most
`3 - p`, and the mixing supplies one. The total degree in the
loop momentum is at most
`(3 - p) + (r - a) + 1 + (1 + a) = 5 - p + r`.
It is below the logarithmic threshold `2 N - 4` by exactly
`m - 3`. This count applies to both barred and hatted
numerators; external sewing introduces no loop momentum.

For the cubic exterior pair, `m = 4`, so the UV pole and the
explicit evanescent finite term it could generate are separately
zero, before projecting on colors or polarizations. For the quartic
exterior triple, `m = 3`; power counting alone gives no such
vanishing. In particular it cannot justify dropping the triple
from the finite Ward sum.

Use generic Euclidean exterior momenta with nonzero nonempty
subset sums. The only repeated denominator in the enumerated routed
loops is the pair adjacent to the valence-two mixing. The explicit
mixing momentum and its adjacent Majorana numerator each vanish
linearly at the coincident soft point. The repeated denominator
therefore behaves at worst like an ordinary simple propagator.
No infrared pole can supply a missing evanescent finite term in
this domain.

The [replay](check-open-derivative-g5-nonlinear-antifield-degree.py)
uses the actual BMHV vertex lists and traverses oriented cycles with
every compatible exterior assignment. It checks 536 candidate words
and 28,480 oriented Wick sites at effective order four. Every site
is strictly below logarithmic degree, with no color restriction.
The [receipt](g5-nonlinear-antifield-degree-summary.json) includes the effective-order-three control, which has 544 degree-saturated sites
among 928. This is a statement about UV and evanescent terms of this
incoming family, not about its barred finite amplitude or the
complete physical Ward sum.
