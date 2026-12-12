# The ordinary g² two-rigid-ghost source Ward row with an exterior plus antifield

The ordinary 1PI source Ward numerator for the contracted `bb` insertion vanishes with a physical gluino and a plus gaugino antifield on the exterior. The result holds coefficientwise in arbitrary physical external momenta, with source transfer nonzero. The statement is about the indicated one-loop source row in pure Majorana BMHV, not the complete one-loop differential or a computation of the marked source by the same method.

We retain the off-shell auxiliary field. Use the same chiral rigid spinor and signed $e^S$ convention as in the [auxiliary and vector partners](bmhv-bb-g2-ordinary-auxiliary-vector-sewing.md). The exterior gluino carries $p$, the exterior plus antifield carries $q$, and the transfer of the composite insertion is $-p-q$. For a simple gauge algebra each surviving color network here contains two structure constants and reduces to the same two-index adjoint trace tensor. The replay uses its nonzero diagonal in the real SU(2) normalization. Removing the two rigid ghosts and $g^2/(4\pi)^2$ leaves four groups in the ordinary 1PI source antibracket:

1. $\Gamma_{bb}(\lambda,D^\ddagger)$ with the auxiliary antifield varied to the plus gaugino antifield. It supplies minus the directly integrated [auxiliary triangle](bmhv-bb-g2-ordinary-auxiliary-antifield-source.md).
2. $\Gamma_{bb}(\lambda,V^\ddagger)$ with the vector antifield varied through the linear plus curvature. It supplies plus one half of the same auxiliary triangle.
3. $\Gamma_{bb}(\lambda^{\ddagger+},V)$ with the vector varied by its rigid supersymmetry transformation. This includes the two linear curvatures at the source and the cubic Yang–Mills plus rigid-curvature vertices, and also the source with a nonlinear curvature when the order allows it.
4. $\Gamma_{bb}(\lambda^{\ddagger+},\lambda^\ddagger)$ with the second antifield varied by the ordinary Majorana Euler derivative. Both rigid-curvature vertices are included, in both cycle orders. The source with a minus antifield supplies an additional two-vertex candidate, included with its actual source normalization. The plus–plus row and the source-minus candidate have zero barred numerator in this projection; the plus–minus row is nonzero.

The sign in the first two groups follows from $s_0\Phi^\ddagger=-\delta_R S/\delta\Phi$ for even $D,V$, the odd differential crossing the exterior gluino, and the plus component of $\xi_0$ being $-1$. In groups 3 and 4 the first exterior slot is the **even** plus gaugino antifield, so there is no extra Leibniz sign. The Euler derivative on the second, even, gaugino antifield is the left derivative of the even Majorana action: the right derivative with respect to the odd elementary gluino differs by a minus sign. Its physical spin row is the projection of $iC_4\bar\gamma^\mu p_\mu$. The rigid vector variation is independently supplied by the linear action rule.

An ordinary gauge gluino-antifield vertex requires ghost and gluino cycle ends. At this order the curvature source has two vector cycle ends and the available ordinary vertices and one quadratic mixing (or two for two gauge antifield vertices) cannot connect the species with the required exterior fields. The antighost variation cannot supply the exterior plus antifield. A linear auxiliary attachment is one-particle reducible and is not added as a fifth term in the composite **1PI** antibracket. The integrated one-loop bulk antibracket with the tree source necessarily leaves a spectator field from the quadratic tree source: its possible spectator species are the vector and the original minus gaugino antifield, neither of which is in this exterior packet. This is a selection on this bilinear 1PI component, not an assertion that the bulk restoring terms vanish in other rows or that connected reducible Ward expansions can omit their external attachments.

## Exact cancellation

The first two groups combine to minus one half of the primitive auxiliary numerator. Taking that reduction preserves the complete finite coefficient: the difference between the barred and full doubled inverse propagator has zero possible finite evanescent residue, by the symbolic trace test in the partner calculation. The other two groups and this half numerator cancel identically on each of the two common three-propagator routes. In binary routing coordinates for $p,q$, their sets are respectively $\{0,q,p+q\}$ and $\{0,p,p+q\}$. The replay compares equality as a polynomial in the loop components and all eight external Cartesian components, separately in each of the four exterior gluino spin components. Dimensional BMHV local replays also give zero pole and zero explicit evanescent finite coefficient for the remaining groups, without canceling one family against another.

There is a second check at two nonexceptional physical momenta and both dotted gluino components: reducing the four source terms separately gives nonzero finite terms which cancel when assembled. For example, at $p=(1,0,2,0)$, $q=(0,1,0,1)$ and dotted component 1, the plus–minus two-antifield term **after** the Euler replacement is
```text
 - 14 log(7)/5 + 4 log(2)/5 + 2 log(5)
```
in the signed source convention. The two projected two-antifield families and one equal-scale calibration were also checked by six direct, unpinched Cartesian simplex integrations (maximum difference less than $10^{-15}$). The calibration has a nonzero scalar triangle and confirms the sign independently of the logarithm-only sample above.

    OPENBLAS_NUM_THREADS=1 python check-bb-g2-ordinary-two-antifield-euler-sewing.py
    OPENBLAS_NUM_THREADS=1 python check-bb-g2-ordinary-two-antifield-direct.py
    OPENBLAS_NUM_THREADS=1 python check-bb-g2-ordinary-plus-antifield-vector-variation.py
    OPENBLAS_NUM_THREADS=1 python check-bb-g2-ordinary-plus-antifield-ward-symbolic.py
    OPENBLAS_NUM_THREADS=1 python check-bb-g2-ordinary-plus-antifield-ward-finite.py

[Symbolic receipt](out/bb-g2-ordinary-plus-antifield-ward-symbolic.json) · [Separate finite amplitudes and sum](out/bb-g2-ordinary-plus-antifield-ward-finite.json) · [Independent triangle quadrature](out/bb-g2-ordinary-two-antifield-direct.json).
