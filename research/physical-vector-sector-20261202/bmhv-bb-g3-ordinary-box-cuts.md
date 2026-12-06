# Ordinary contracted bb: g³ scalar boxes and the higher-order color census

This check uses the same gauge-fixed physical Majorana BMHV
prescription and source normalization as the
[two-field ordinary Ward replay](bmhv-bb-g2-ordinary-ward-closure.md).
We evaluate the actual barred numerators of the incoming ordinary
one-loop graphs for the three-exterior-field packet
$\bar\lambda,V_\mu,V_\nu$ at order $g^3$. Only their **scalar box
coefficients** are assembled here. The triangular, bubble and
finite rational terms of the three-field Ward sum have not been
assembled in this test.

## Complete list of candidates for a four-distinct-route master

The linear tree Ward maps on the incoming three-field source
give the vector, gluino-pair, both bulk gluino-antifield,
vector-antifield and antighost branches. The original source
minus-antifield branch has at most three distinct routes. The
nonlinear tree Ward maps, and the sewing with one-loop bulk
vertices, also have at most three distinct routes: the nonlinear
map inserts both exterior fields into a two-exterior-point
source kernel, and the bulk loop has no independent composite
transfer. Hence neither can supply a scalar box in this packet.
Evanescent numerators are needed for the local finite result,
but cannot supply a finite scalar box coefficient here. The
unit-power scalar boxes are finite at the chosen off-shell
kinematics. Apparent infrared poles of the repeated-route
masters are kept in a separate lower-master reduction.

Use both linear Majorana Euler maps, both gluino placements
in the linear curvature replacement, and the previously
checked signs on the vector-antifield and antighost. With
noncommuting exterior colors $(1,2,3)$ in $SU(2)$, the probe
used two independent nonexceptional momentum triples and both
barred gluino components:
\[
\begin{aligned}
 &(1,0,2,0),\quad (0,1,0,1),\quad (1,-1,1,0),\\
 &(1,2,0,1),\quad (-1,1,2,0),\quad (0,1,-1,2).
\end{aligned}
\]
The vector polarizations are $(1,0,0,1)$ and $(0,1,1,-1)$
for the second and third exterior slots. The transfer of
the insertion is the negative sum of the three momenta.
Individual coefficients are nonzero. Each of the three
cyclic scalar boxes cancels independently with **zero exact
coefficient** in the ordinary Ward sum at the checked projections.
We do not identify scalar functions at unequal invariants.

## Repeated routes are retained

For four distinct shifts $P_i$ set $D_i=(\ell+P_i)^2$ and
translate $P_0$ to zero. The three independent shifts determine
the parallel component of $\ell$ by
$2\ell_\parallel\cdot P_i=D_i-D_0-P_i^2$.
Write $P(D)=D_0-\ell_\parallel^2$ for the squared transverse
momentum. The radial measure in these variables, up to its constant
Jacobian, is $P(D)^{(d-5)/2}d^4D$. Let $N(D)$ be the
Cartesian numerator after the transverse angular average. An
ordinary box with all unit powers has coefficient $N(0)$ at $d=4$.
If $D_i$ occurs twice, its maximal residue divided by the unit box
residue is instead
\[
 \partial_i N(0)-\frac12 N(0)\frac{\partial_i P(0)}{P(0)}.
\]
This follows by taking the residue at a double pole before
setting $D_i$ to zero. In particular, the shifted vector-antifield
and ghost branches with a repeated propagator are not treated as
four independent propagators.

A separate check of the doubled scalar formula uses Feynman
parameters. Define the Cayley matrix $Y_{ij}=(P_i-P_j)^2$,
the vector $\beta=Y^{-1}\mathbf{1}$ and the row $u_i$ of
$Y^{-1}$. Write $I_n^{d}$ for the scalar $n$-gon with unit
powers. For a doubled line $i$, simplex integration by parts gives
\[
 I_{4,i^+}^{d}
 =(1+2\epsilon)\beta_i I_4^{d}
 +\sum_j (Y^{-1})_{ij}\,I_{3,\mathrm{omit}\,j}^{d-2},
 \qquad d=4-2\epsilon.
\]
In fact $F=x^T Yx/2$ on the simplex and the tangent vector
$u_i-\beta_i x$ has dot product $x_i-2\beta_i F$ with
$\nabla F$. Its boundary flux gives the omitted-line triangles
and its divergence gives the displayed box term. The same
calculation for a dimension-shifted triangle reduces it to
dimension-shifted bubbles and an $\epsilon$-suppressed ordinary
triangle. The dimension-shifted massless bubble at scale $s$
is $-2(1-2\epsilon) I_2^{d}(s)/s$. The code checks the scalar
box coefficient against the maximal residue exactly, and the
doubled scalar integral against independent six-dimensional
quadrature and four-dimensional endpoint-subtracted pole and
finite quadrature, in two geometries and on all eight doubled
choices. This scalar validation is not a calculation of the
remaining tensor integrals.

## Color census through four exterior slots

The connected ordinary source networks were separately checked
at $g^3$ and $g^4$ in all seven incoming branches (14,016 and
450,624 ordered Wick assignments, respectively). After internal
metrics are collapsed, each nonzero row has each internal index
twice, each exterior index once, and one connected cycle.
A tree ending at the cycle reduces to an iterated commutator;
opening it as an adjoint endomorphism expands the row into adjoint
trace words. At three exterior slots there is one trace up to
sign, detected by $(1,2,3)$. At four exterior slots cyclicity and
reversal leave the three words $ABCD$, $ABDC$, $ACBD$.
The assignments $(1,1,2,2)$, $(1,2,1,2)$, $(1,2,2,1)$ give the
three evaluation rows $(1,1,0)$, $(0,1,1)$, $(1,0,1)$ of determinant
2. The $SU(2)$ trace identity used to obtain these rows is checked
on all 81 assignments. The replay keeps reconstructed coefficients
of the universal adjoint trace words; it does not replace them
by group-specific products of deltas. Sewing one connected adjoint
tree to a one-cycle color factor preserves the hypothesis.
Disconnected color networks and optional source finite tensors
are outside the argument. This removes the group-size dependence
of the color audit, not the calculation of the kinematic
coefficient on any of these trace words.

## Replay

Run with the pinned Stage 25/35 sibling engines:
```sh
python audit-bb-higher-ordinary-color.py --order 3 out/bb-ordinary-color-census-g3.json
python audit-bb-higher-ordinary-color.py --order 4 out/bb-ordinary-color-census-g4.json
python check-bb-g3-ordinary-box-cut.py --sample 0 --spin 0 out/bb-g3-ordinary-box-cut-s0-spin0.json
python check-bmhv-doubled-box-parametric.py
```
