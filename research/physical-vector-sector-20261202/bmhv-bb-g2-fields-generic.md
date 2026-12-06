# Direct BMHV Ward comparison at unrestricted two-field kinematics

This calculation concerns the one-loop order-$g^2$ part of the color-contracted
$s_1(bb)$, with external dotted gluino and vector, in pure Majorana
$\mathcal N=1$ $SU(2)$ SYM. The insertion is the product of the BV-completed
letters $b_A=-(\kappa_{AB}\bar f_{++}^B+2it\lambda_A^{\ddagger-})/4$,
where $t$ is the commuting rigid ghost coordinate. We use the same shifted
Feynman-gauge rules and projected $\overline{\mathrm{MS}}$ representative as
the [earlier check](bmhv-bb-g2-ordinary-ward-closure.md), with four-dimensional
external indices and $d=4-2\epsilon$ loop integration. No finite change of the
source is made.

The external gluino and vector carry momenta $p,q$, respectively. The
insertion carries $-p-q$, rather than zero momentum. Both gluino
polarizations and all four vector components are included. The replay uses
diagonal external color $1,1$; in the real $SU(2)$ basis the contracted
result is color diagonal by adjoint invariance.

## Two independent calculations

The ordinary source graphs have exterior two-vector and Majorana-pair
form factors, a minus gluino antifield from the completed letter, plus
and minus bulk rigid curvature antifields, a vector antifield, and an
antighost. These are sewn with the corresponding classical variations.
In particular, the shifted vector-antifield/antighost pair is checked
as a Cartesian numerator identity before integration. On the
vector-antifield ring the internal gluino and ghost share one routed
momentum; their denominator is squared in the triangle with a repeated
route. The ordinary bulk gluino Euler and vector-antifield two-point
vertices are then sewn into the tree source. Their scale logs and pole
cancel; their finite constants are unequal, so dropping their net
finite correction gives a different answer.

To integrate without choosing exceptional kinematics, rescale $p=u$,
$q=b u+c v$, where $u,v$ are arbitrary orthonormal real four-vectors
and $c\ne0$. Here the scalars $b,c$ are just proof coordinates, not
the source letters or fields. The fixed external chiral frame is not
rotated. Average the loop numerator in the two-dimensional barred
plane orthogonal to $u,v$ and reduce the remaining scalar radial moments
in $4-2\epsilon$ dimensions. Keep the order-$\epsilon$ part of the radial
projector against poles, and add explicit hat moments from a separate
tensor calculation. Split the pole, scalar triangle and three log tags
(the renormalization scale, $q^2$, and $(p+q)^2$ at $p^2=1$) before
comparison. The replay compares coefficients over exact rational
functions in $b,c$, reducing only modulo $u^2=v^2=1$ and $u\cdot v=0$.
Homogeneity restores $p^2$ after the separate log cancellations.
No fixed-kinematics fitting is used.

The second calculation Wick-contracts the BMHV marked insertions directly;
it does not use any ordinary triangle, finite source partner, or sewn bulk
dressing to obtain its polynomial. Its physical normalization is
$-1/4$ times the signed engine result. The exact literal amplitude strips
$t g^2/(4\pi)^2$; the JSON receipt gives the corresponding signed engine
polynomial for every exterior spin and vector component.
For example, the coefficient of $V_0$ in the $\bar\lambda_{\dot1}$ row
in the literal normalization is
\[
 \frac{i}{12}\left[
 (p_1-ip_2)^2+2(p_1-ip_2)(q_1-iq_2)+6(q_1-iq_2)^2
 \right].
\]
This is a component of the local amplitude; the separate ordinary source
diagrams are not local polynomials. No exterior on-shell equation or
integration by parts in the insertion position is imposed.

## Scope and replay

This is the contracted fields-only two-field Ward packet at $g^2$, not
a closure of all $s_1$, higher $g$ packets, or arbitrary covariant
derivatives on open-color input letters.

```sh
replay_dir=$(mktemp -d)
replay_script=$(python research/physical-vector-sector-20261202/prepare-bmhv-g2-fields-replay.py "$replay_dir")
OPENBLAS_NUM_THREADS=1 python "$replay_script"
```

Run from the root of the repository; the materialized replay needs NumPy and SymPy.
The angular reduction is shared with the exterior-minus-antifield replay.
The JSON result is `out/bb-g2-fields-generic.json`.
