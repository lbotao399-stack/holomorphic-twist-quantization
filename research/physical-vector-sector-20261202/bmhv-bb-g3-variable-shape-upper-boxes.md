# Ordinary BMHV g³ boxes on a continuously variable rank-three shape

Keep the fixed Majorana BMHV definition of the color-contracted \(bb\)
source, the two rigid ghosts, and exterior \(SU(2)\) colors \((1,2,3)\)
for \(\bar\lambda_{\dot1}(p),\lambda^{\ddagger-}(q),V_1(r)\).
The new calculation varies a real parameter \(z\):
\[
 p=(1,0,2,0),\qquad q=(0,1,0,1),\qquad r=(z,-1,1,2).
\]
The insertion carries \(-p-q-r\). The Gram determinant is
\(8z^2-8z+47>0\). In particular \(r^2=z^2+6\) and
\((p+r)^2=z^2+2z+15\), while \(p^2=5\) and \(q^2=2\).
This is a genuine shape deformation, not a common scaling or rotation.

The seven upper source Ward partners are contracted separately with the
symbolic numerator in \(z\); no coefficients of their final amplitudes
are fitted from samples. Keep every scalar box tagged by its six
virtuality polynomials up to a common permutation of the four vertices.
An inverse propagator in the unreduced numerator pinches a simple
line, but can lower a repeated propagator without removing the line.
The computation retains precisely the inverse-propagator powers that
leave all four routes and reduces the resulting raised boxes by the
dimensionally regulated integration-by-parts recurrence. The scalar
unit-power box is finite on this family, so terms multiplying its
coefficient by \(\epsilon\) cannot contribute to its finite coefficient.
This is not permission to drop such terms in the pole, logarithm or
finite local part of the amplitude.

The box coefficients in the signed source-engine normalization are
listed by Ward partner in the attached receipt. Each partner reproduces
the independently stored full scalar reduction at \(z=2\). For the
vector-to-gluino partner an additional direct fixed-point full reduction
at \(z=3\) checks all three separate box coefficients. At \(z=3\), for example, the box with successive lexicographically
canonical edge data \((2,5,19,7,15,34)\) has coefficient
\(1129677/6859-956449i/27436\) in the vector-to-gluino partner;
the complete sum of partners has zero in this channel. The seven upper
partners sum to zero in each distinct box label for all \(z\). The lower
partners have at most two exterior momenta entering the loop; the bulk
loops have at most three entering legs whose momenta sum to zero, with
the other exterior insertion spectator to the loop. Neither sector has
four distinct routes. No twisted amplitude or marked target is required
for this particular box cancellation.

This closes only **the ordinary four-route scalar box coefficients in
one polarization on this one-parameter family**. It does not close the
triangle and log coefficients, the explicit evanescent terms, or the
complete ordinary amplitude for variable \(z\). The full result at two
fixed rank-three points is still the separate
[polarization calculation](bmhv-bb-g3-minus-antifield-polarization-basis.md).

## Replay

In the prepared replay worktree with the existing geometry-0 receipt:

    OPENBLAS_NUM_THREADS=1 python check-bb-g3-variable-shape-boxes.py

See [the coefficient receipt](out/bb-g3-variable-shape-upper-boxes.json).
