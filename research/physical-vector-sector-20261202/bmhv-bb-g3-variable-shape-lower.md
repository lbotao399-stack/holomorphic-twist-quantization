# Complete lower ordinary BMHV source on the variable rank-three shape

The contracted \(bb\) source, two rigid ghosts, and ordered
\(SU(2)\) exterior \(\bar\lambda_{\dot1}(p),\lambda^{\ddagger-}(q),V_1(r)\)
are fixed as in the [variable box test](bmhv-bb-g3-variable-shape-upper-boxes.md).
The momenta are \(p=(1,0,2,0), q=(0,1,0,1), r=(z,-1,1,2)\).
This note computes the three nonlinear **lower-source** Ward terms
in signed source-engine units, not the completed \(s_1(bb)\).

* The lower plus-antifield sewing is zero. Its nonlinear Euler
  factor vanishes on this polarization.
* The lower minus-antifield sewing is \(8i[B_{11}((p+r)^2)+B_{11}(q^2)]\),
  where \(B_{11}(x)=1/\epsilon+\log(\mu^2/x)+2+O(\epsilon)\).
  The two bubbles carry independent scales. The pole is
  \(16i/\epsilon\); the barred rational finite term is \(32i\).
* The lower vector-antifield sewing joins \(q\) and \(r\) via the
  nonlinear rigid curvature vertex. Its loop has effective momenta
  \(p,q+r\) and nonzero transfer. The pole and explicit evanescent
  finite term both vanish. The coefficient of the scalar triangle
  with squared invariants \((5,z^2+10,z^2+2z+19)\) is
  \[
    \frac{i(28z^6+60z^5+639z^4+1418z^3+3255z^2+9108z-626)}
         {8(2z^2-2z+23)^2}.
  \]
  Its barred rational finite term is
  \(i(-4z^2+4z-37)/(4z^2-4z+46)\).
  Its three separate logarithms are retained in the receipt.

The lower minus Euler factor from the pinned Majorana row is
\(-i\). To see the two bubble coefficients independently, the barred
minus rigid tensor is
\(-(\bar u\otimes\bar v-\bar v\otimes\bar u)/2\)
for \(u=(1,0,0,i)\), \(v=(0,1,-i,0)\), and the cubic source
curvature tensor is \(u\otimes v/2\).
The first tensor squares to zero, killing the triangle with two
rigid vertices joined by an internal vector. Its contraction with
the source tensor is \(-1\). The factor two from the spectator source,
two vector-line attachments, and the \(SU(2)\) adjoint factor two
then give \(-8\) for each bubble before multiplying the Euler factor.

The script computes Wick numerators and all finite terms independently
of that argument. It uses a sparse inverse-propagator polynomial over
the exact field of Gaussian rational functions of \(z\); it retains
the \(O(\epsilon)\) transverse angular correction wherever the
ordinary scalar integral has a pole. An independent Taylor replay
keeps the explicit BMHV evanescent numerator terms. Every packet
agrees with the previous full calculation at \(z=2\) and a new direct
fixed-point calculation at \(z=-1\). No Ward-cancellation target or
marked amplitude is an input.

The lower-source total pole is \(16i/\epsilon\); combined with the
[complete bulk result](bmhv-bb-g3-variable-shape-moving-bulk.md)
the ordinary lower-plus-bulk pole and explicit evanescent finite
part are \(12i/\epsilon\) and \(8i\), respectively. The remaining
upper-source channels must be integrated independently.

In the prepared replay layout run:

    OPENBLAS_NUM_THREADS=1 python check-bb-g3-variable-shape-lower.py

[Exact receipt](out/bb-g3-variable-shape-lower.json).
