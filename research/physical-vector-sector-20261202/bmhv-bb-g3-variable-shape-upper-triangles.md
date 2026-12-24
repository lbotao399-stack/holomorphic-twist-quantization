# Two upper-only ordinary BMHV triangles on the variable shape

Use the [same variable projection as the box calculation](bmhv-bb-g3-variable-shape-upper-boxes.md):
the color-contracted completed \(bb\) insertion with nonzero transfer,
two rigid ghosts, and exterior
\(\bar\lambda_{\dot1}(p),\lambda^{\ddagger-}(q),V_1(r)\)
with \(SU(2)\) colors \((1,2,3)\). The Euclidean momenta are
\(p=(1,0,2,0), q=(0,1,0,1), r=(z,-1,1,2)\).
The two scalar triangle tags are
\[
 (2,z^2+6,z^2+10),\qquad (7,z^2+6,z^2+2z+19),
\]
with entries the three squared invariants, kept as polynomials and
identified only up to simultaneous vertex permutation. These two
channels have no lower-source or bulk support, as explained in
[the fixed-bulk analysis](bmhv-bb-g3-variable-shape-fixed-bulk.md).

## Direct coefficient calculation

Replay the seven ordinary upper source partners with \(z\) retained
in the Wick numerators. Keep (i) loops already on three distinct
routes and (ii) loops on four routes that pinch to a relevant facet.
For the four-route numerators, discard a monomial only if it would
also pinch a route in the selected facet. When the first pinching
leaves a positive power of the removed inverse propagator in the
numerator, average that residual power in the remaining loop.
The transverse dimension is one before the first pinch, and two
in the three-route loop at \(\epsilon=0\).

The reduced unit-power massless triangle is finite at these off-shell
kinematics. Its coefficient in an untouched *raised* scalar triangle
vanishes at \(\epsilon=0\): in the first raising the factor
\(3+1-4+2\epsilon\) multiplies the unit-power triangle, and the
other terms pinch to bubbles. The same follows at higher powers by
the recurrence. An untouched raised four-route scalar integral also
has no finite triangle coefficient: its pinches have total denominator
power at least four, so give raised triangles. Thus it is necessary to
keep the repeated denominators during numerator reduction but not to
include their raised scalar masters as independent finite triangle
coefficients. This statement is only about scalar triangle
coefficients, not about the poles or local finite terms of raised
integrals. No marked amplitude is used to set any coefficient.

Both tagged sums are identically zero on this real one-parameter
family. The attached exact receipt separates the contributions of
loops with three and four distinct routes before summing. Each
packet's two coefficients also recover the existing independent full
integral reduction at \(z=2\). Both vector-to-gluino coefficients
also independently agree with a new full reduction at \(z=3\).
A separate reducer regression with route shifts
\(0,e_1,2e_2,3e_3\) and numerator equal to the cube of the fourth
inverse propagator gives \(117/2\) for a simple box and
\(18,9,9\) when one of the live routes is doubled, in route order.
This is a direct calculation of two
of the six triangle channels, **not** of the full ordinary amplitude:
four other triangle channels, logarithms and local terms still
require their own variable-shape evaluation.

Run in the prepared replay worktree:

    OPENBLAS_NUM_THREADS=1 python check-bb-g3-variable-shape-upper-triangles.py

[Exact receipt](out/bb-g3-variable-shape-upper-triangles.json).
