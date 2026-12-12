# The two-rigid-ghost minus-antifield row at one loop in BMHV

Use the pinned off-shell Majorana action with weight $e^S$, shifted
Feynman gauge, $d=4-2\epsilon$, and the chiral ghost $t(-1,0,0,0)^T$.
Use the contracted insertion
`bb = kappa(f_{++}+2it lambda^{ddagger-}, f_{++}+2it lambda^{ddagger-})/16`,
where the curvature and exterior slots are physical. The exterior
gluino carries $p$, the exterior $\lambda^{\ddagger-}$ carries $q$,
and the source carries $-p-q$. The two momenta are independent.
Each two-index color contraction is proportional to the common adjoint
trace tensor. The amplitudes displayed below use its nonzero diagonal
in the real $SU(2)$ normalization. In the signed replay the
normalized curvature letter is (i f_{++}/2) plus (t) times its
minus antifield coordinate. Since (i(f_{++}+2it\lambda^{\ddagger-})/2
=i f_{++}/2-t\lambda^{\ddagger-}), the replay's exterior minus
antifield coordinate is (-\lambda^{\ddagger-}). Together with
the (-1/4) normalization of the two curvature factors, this is
a net (+1/4) in the one-antifield row. The receipts retain the
unconverted signed Wick polynomials as well.

## Direct marked calculation

Strip $t^2g^2/(4\pi)^2$ and use the literal insertion. For exterior
$\bar\lambda_{\dot1}$, the three finite contributions are:

| Location of the minus gaugino antifield | Marked Wick attachments | Finite coefficient |
|---|---:|---:|
| At the insertion, on the spectator factor multiplying the hatted Euler cut | 4 | $-(p_1-ip_2)$ |
| On a rigid two-vector curvature vertex | 24 | $(p_1-ip_2)/3+2(q_1-iq_2)/3$ |
| On the ordinary gauge antifield vertex, together with the shifted antighost–gluino propagator insertion | 32 | $(p_1-ip_2)/3+(q_1-iq_2)/6$ |

Their sum is
$$
 -\frac13(p_1-ip_2)+\frac56(q_1-iq_2).
$$
For $\bar\lambda_{\dot2}$ replace $p_1-ip_2$ by $ip_0-p_3$ and
$q_1-iq_2$ by $iq_0-q_3$. The undotted rows vanish.
The pole is zero in each marked family. The hatted propagators,
the nonlinear hatted Euler insertion, and the shifted mixing are kept.
The independent shifted-simplex and Taylor calculations agree
per Wick attachment. The rigid-degree-one three-gluino bulk mark
on the same cycle as the source has no candidates here. The direct
rigid-degree-two bulk mark with a minus antifield is [zero before
integration](bmhv-bb-xi2-minus-antifield-selection.md).

The (q)-dependence is a genuine transfer test. Replacing it by
(-p) at the start reduces two independent coefficients to one;
in particular the ordinary bulk two-point dressing below cannot
supply the (q)-term.

## Independent ordinary Ward calculation

The varied vector antifield uses the **minus** linear curvature
row; the proportionality to the auxiliary triangle in the
[plus-antifield calculation](bmhv-bb-g2-ordinary-plus-antifield-ward-closure.md)
does not apply. The auxiliary variation to the minus antifield
vanishes because the minus rigid spinor component is zero. The
ordinary two-field source graphs give six nonzero groups:

1. Vary the vector while the original source-minus antifield is exterior.
2. Vary the vector antifield through its linear rigid curvature.
3. Vary the vector while the minus antifield is on a rigid curvature vertex.
4. Vary a plus antifield through the Majorana Euler derivative, with
   the exterior minus antifield on a second rigid curvature vertex.
5. Vary a minus antifield on a rigid curvature vertex, with the original
   source-minus antifield exterior.
6. Vary the original source-minus antifield, with the exterior minus
   antifield on a rigid curvature vertex.

The nominal minus–minus two-rigid-curvature family and the original
spectator with a varied plus curvature have identically zero barred
numerator. The two placements of the original spectator must both be
enumerated before projection, even though the antifields are even.
The ordinary primitive antighost cannot vary into a gaugino antifield
on this linear projection. The auxiliary, vector and gaugino
antifields are not propagating external slots.

The independent full-dimensional local check gives zero explicit
evanescent finite coefficient and zero **total** UV pole in the
ordinary source sum. Unlike the plus row, individual ordinary
source graphs can have nonzero poles and logarithms. At two
nonexceptional momentum pairs and both dotted polarizations the
scalar triangles and logarithms cancel exactly in the sum of separately
integrated groups.

There are also two ordinary integrated bulk two-point insertions
in the Ward bracket with the tree source: the rigid vector-antifield
form factor of relative finite constant 2 and the gluino Euler
form factor of relative finite constant 1. The tree branches have
opposite signs, so the common pole and common logarithm cancel but
the rational difference survives. For the first dotted polarization
that rational difference is $-(p_1-ip_2)$ in literal $bb$ normalization.
The tree source must leave a minus antifield spectator in this
channel. The extra finite bulk restorers in the pinned scheme have
zero bracket here: the pure-vector functional cannot hit the
required conjugate antifield, and the quadratic plus-antifield
restorer cannot hit a physical gluino in the tree source.

For example, at $p=(1,0,2,0),q=(0,1,0,1)$, the ordinary 1PI
source subtotal is $5/6-4i/3$ and the bulk correction is $2i$,
giving $5/6+2i/3$ exactly, in agreement with the marked sum.
There is no use of equations of motion on exterior fields,
an integrated-total-derivative equivalence, or a twist diagram as input.
This checks one projected $g^2$ BV channel, not the full $s_1$.

### Unrestricted ordinary finite integration

For the scalar integrations use homogeneity to set \(p^2=1\) and
write the actual exterior vectors as an arbitrary oriented
orthonormal pair with \(q=b p+c v\). The components of the
unit vectors \(p,v\) remain independent polynomial variables modulo
their three orthonormality relations; the chiral spinor is **not**
rotated to a preferred orientation. The loop numerator is first
averaged over its two barred transverse components using the
four-dimensional projector to that plane. This is only a barred
angular average, and does not set the hatted part of the denominator
to zero. The resulting radial polynomial is reduced using the
full-dimensional scalar propagator powers, keeping the pole-times-
angular-expansion term. The explicit hat numerator contribution is
checked separately. In degenerate but nonexceptional Euclidean
limits, the resulting local polynomial is read by continuation.

The exact rational-function computation then leaves separate zero
remainders for the pole, scalar triangle, scale logarithm and both
independent momentum logarithms, in each dotted polarization.
The finite ordinary source result for the first dotted row is
$$
 \frac23(p_1-ip_2)+\frac56(q_1-iq_2).
$$
The separately computed ordinary bulk dressing subtracts
\(p_1-ip_2\), leaving exactly the independently marked answer
at unrestricted nonexceptional kinematics. No step fits the
amplitude from the two numerical momentum pairs.

    OPENBLAS_NUM_THREADS=1 python check-bb-g2-ordinary-minus-antifield-ward.py
    OPENBLAS_NUM_THREADS=1 python check-bb-g2-marked-minus-antifield-ward.py
    OPENBLAS_NUM_THREADS=1 python check-bb-g2-minus-antifield-angular.py

[Separate ordinary amplitudes](out/bb-g2-ordinary-minus-antifield-ward.json) ·
[Direct marked receipt](out/bb-g2-marked-minus-antifield-ward.json) ·
[Unrestricted ordinary integration](out/bb-g2-minus-antifield-generic.json)
