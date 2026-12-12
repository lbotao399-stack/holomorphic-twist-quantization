# Contracted bb: one exterior gauge ghost and one gluino antifield

Use pure Majorana BMHV $\mathcal N=1$ $SU(2)$ SYM, projected
$\overline{\mathrm{MS}}$, shifted Feynman gauge, and the contracted
product of $b_A=-(\bar f_{++,A}+2it\lambda_A^{\ddagger-})/4$.
Here $t$ is the commuting rigid ghost. The two exterior legs are,
in order, the ordinary gauge ghost of momentum $p$ and a gluino
antifield of momentum $q$, both of color 1 in the real $SU(2)$
basis; the source transfer is $-p-q$. The answer below strips
$t g^2/(4\pi)^2$.

## Direct marked calculation

The only contributing primitive triangle has the bilinear
evanescent variation of the completed source (both choices of
varied factor). The source connects through an ordinary gluino
and a vector to the gauge gluino-antifield vertex and the ordinary
ghost–vector vertex, respectively. The latter two vertices share
a ghost propagator. The gauge ghost is exterior at the ordinary
ghost–vector vertex, and the gluino antifield is exterior at the
gauge gluino-antifield vertex. Putting both exterior slots on the
gauge antifield vertex leaves only one interior leg there and is
not a primitive cycle. The source-minus spectator already contains
a rigid ghost and cannot occur with the marked evanescent variation
at this rigid degree. The bulk cubic gluino defect, which has no
vector leg, yields no primitive cycle in this packet at $g^2$.
Other gauge, vector and gluino vertices are excluded at this order
by the cycle species and coupling budget.

For each gluino antifield component, the primitive marked triangle
has four ordered Wick attachments. Barred-angular integration and an
independently shifted simplex-moment implementation agree per
attachment, including the numerator coefficients needed against the
dimensional pole. The final pole is zero. The three components other
than $\lambda^{\ddagger-}$ vanish. For the literal source and
$\lambda^{\ddagger-}$, the finite coefficient is
\[
 \frac{(p_0+i p_3)(q_1-iq_2)-(p_1-i p_2)(q_0+iq_3)}{12}.
\]
For example, $p=(1,0,2,0)$ and $q=(0,1,0,1)$ give $-1/12$;
$p=(2,0,1,-1)$ and $q=(1,2,-1,1)$ give $(4+i)/12$.
There is no exterior equation of motion in this result.
The signed internal coordinate for the minus antifield is the
negative of the physical one; combined with the usual $-1/4$
two-curvature normalization this gives $+1/4$ on this row.

## Independent ordinary Ward calculation

The nonzero primitive ordinary source partners are
$\Gamma_{bb}(c,V^\ddagger)$ with the vector antifield varied through
the linear rigid curvature, and $\Gamma_{bb}(V,\lambda^\ddagger)$
with the vector varied to the gauge ghost. In the first term the exterior
ghost precedes the odd vector antifield, and this fixes the ordered
sewing sign. In the second term the gluino antifield can come from an
ordinary rigid-curvature vertex or, for the minus component, from the
original source. The latter diagrams were evaluated and vanish after
the longitudinal gauge-ghost contraction. Replacing the rigid-curvature
vertex by the gauge-antifield vertex with one quadratic ghost–gluino
mixing has no compatible cycle, as checked by the direct census.

The ordinary antighost variation cannot give the target exterior
gluino antifield. An auxiliary antifield at zero rigid degree
requires an internal auxiliary line, with no primitive coupling to
the curvature source at this order. The one-adjoint exterior source
vanishes by color. For the ordinary bulk two-point bracket with the
tree source, only the original minus antifield could remain as a
spectator. The varied vector couples to the exterior gauge ghost
longitudinally, so the linear source curvature kills this term.

Both independent off-shell examples use three distinct squared
separations. The ordinary triangle and logarithm coefficients cancel
exactly, leaving the same local expression as the marked triangle.
In the first example, before multiplying by the normalization factor
$1/4$, the rational terms of the two nonzero ordinary partners are
$-1/2$ and $+1/6$, with no explicit hat numerator term in their sum.
This comparison is for the indicated projected BMHV representative;
it does not fix an arbitrary additional finite change of the source.

The unrestricted ordinary calculation writes $p=u$ and
$q=\beta u+\gamma v$ after fixing one scale, with arbitrary
orthonormal four-vectors $u,v$. It keeps the fixed chiral frame,
the explicit hat contribution, and the $\epsilon$ expansion of
the angular projector times poles. The pole, scalar triangle,
three log tags, and local remainder against the marked tensor
all vanish separately for each of the four components. The
remainder comparison uses exact rational functions and polynomial
reduction by the three orthonormality relations, not interpolation
from the two displayed numbers.

## Replay

Run from the repository root:

    replay_dir=$(mktemp -d)
    python research/physical-vector-sector-20261202/prepare-bmhv-g2-fields-replay.py "$replay_dir"
    OPENBLAS_NUM_THREADS=1 python "$replay_dir/stage36/ch3_2_3_5/check-bb-g2-marked-mixed-ghost-antifield.py"
    OPENBLAS_NUM_THREADS=1 python "$replay_dir/stage36/ch3_2_3_5/check-bb-g2-ordinary-mixed-ghost-antifield.py"

[Marked result](out/bb-g2-marked-mixed-ghost-antifield.json) ·
[Ordinary comparison](out/bb-g2-ordinary-mixed-ghost-antifield.json)
