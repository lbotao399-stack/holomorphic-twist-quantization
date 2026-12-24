# The plus-gluino antifield removes the nonlocal Ward residual

This corrects the graph census in the [prior graded bulk
sewing](open-derivative-graded-bulk-sewing.md). The source contains
the minus gluino antifield at tree level, but that does **not**
restrict the exterior antifield of its one-loop incoming amplitude.
The ordinary cubic bulk vertex
$\lambda^{\ddagger+}(s_0\lambda_+)_{V^2}$ can supply an exterior
plus antifield. Its **linear Euler variation** then belongs in the
one-loop source Ward difference with a barred exterior gluino.

On the previous single-longitudinal SU(3) projection, the missing
incoming contribution has two ordered orientations of one triangle.
The composite insertion is the connection term in
$$
 -\frac14\big[(\nabla_{+\dot1}\widehat f)_A\widehat f_B
             -\widehat f_A(\nabla_{+\dot1}\widehat f)_B\big],
 \qquad \widehat f=f_{++}+2it\lambda^{\ddagger-}.
$$
The spectator vector is attached to this insertion. The other two
vertices are the ordinary Yang–Mills cubic vertex with the exterior
longitudinal vector, and the plus-gluino antifield vertex with the
exterior antifield. All three internal lines are vectors. In the
Majorana convention of the replay, the antifield polarized by the
first dotted outgoing gluino is replaced by
$i q_\mu(C\gamma^\mu)_{+,\dot1}\bar\lambda_{\dot1}$, with
$q$ the actual incoming antifield momentum label.
There is no projection onto the antifield appearing in the tree
source when evaluating this variation.

Both ordered residues are exactly zero in this projection, which
is why the ordinary pole test did not detect the omission. At the
anchor $q=(1,0,2,0)$ and $\mu^2=1$, each orientation contributes
$0.155958115626+0.015613200877i$ after the Euler variation,
with the rigid ghost and $g^3/(4\pi)^2$ stripped. The remaining
barred gauge-antifield alternatives and the new lower antifield
image with the nonlinear variation give zero on these four nodes,
not as statements about the unrestricted tensor.

## Two independent checks of nonlocal cancellation

| Active shear node s | Scalar triangle coefficient before | Additional plus-antifield coefficient | Finite plus-antifield sum |
|---:|---:|---:|---:|
| -1 | -45i/8 | +45i/8 | 0.138083768748 + 0.432299546265 i |
| 0 | -9i/8 | +9i/8 | 0.311916231252 + 0.031226401754 i |
| 1 | -18 - 207i/8 | +18 + 207i/8 | 0.186387930069 - 0.325329642932 i |
| 2 | -270 - 1611i/8 | +270 + 1611i/8 | 0.089728404464 - 0.311420721775 i |

First, the scalar triangle coefficient cancels **exactly at each
of the four nodes**, including the repeated-route box terms.
For each three-route term, resolve the loop momentum into the
plane of its two routing differences and the orthogonal complement.
The transverse angular average is computed by exact pairings of
the Cartesian projector. For extracting the finite, ordinary
scalar triangle coefficient the complement dimension can be set to
two. The parallel contractions and the transverse norm are written
as polynomials in the three inverse propagators. A term with all
three inverse powers equal to one is the simple scalar triangle.
A term with one doubled propagator reduces by the three equations
obtained from integrating the divergence of the corresponding
$r+P_i$ vector over the unit-power triangle. The triangle
coefficient in those equations is proportional to $d-4$; with
nonexceptional Euclidean kinematics the simple scalar triangle
is finite. Thus doubled scalar triangles do not supply another
finite simple-triangle coefficient. Their bubble and local terms
are retained in the separate direct integrations; the cut test is
not an evaluation of those terms.

Second, reintegrating the full new numerators gives the finite
third difference $+0.328229539265+0.325947866019i$,
the opposite of the previous finite ordinary residual. With all
included signed source and bulk terms the third difference is
zero to the observed quadrature accuracy, checked in two
quadratures and at two common subtraction scales. No fitted
local operator or finite scheme change was used.

This closes the identified **nonlocal contrast in one open-color
first-derivative projection**. The local finite coefficient,
the unrestricted color and momentum tensor, other exterior
antifields and all other $g$ sectors of the one-loop differential
are not established by this check.

Replay in the Stage 36 work directory:
```sh
python check-open-derivative-additional-antifields.py open-derivative-graded-bulk-sewing-validation.txt
```
