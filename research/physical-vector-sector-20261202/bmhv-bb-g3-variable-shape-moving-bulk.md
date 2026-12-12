# Ordinary BMHV cubic bulk loop with a minus-antifield spectator

This closes the remaining **bulk** group on the one-parameter
\(g^3\) projection of the contracted \(bb\) source. Use two rigid
ghosts, ordered \(SU(2)\) colors \((1,2,3)\), and exterior
\(\bar\lambda_{\dot1}(p),\lambda^{\ddagger-}(q),V_1(r)\), with
\(p=(1,0,2,0),q=(0,1,0,1),r=(z,-1,1,2)\).
Here the minus antifield attaches to the tree source. The cubic loop
carries \(-p-r,p,r\); its scalar invariants are
\(5,\ z^2+6,\ z^2+2z+15\).

All five actual graph groups are contracted separately: Euler
fermion exchange, Euler vector exchange, and the three rigid groups
formed with an ordinary gluino vertex and, respectively, a second
gluino, a three-vector, or a ghost-vector vertex. The ordinary
numerators retain \(z\) during Wick contraction. An independent
UV Taylor replay with the BMHV hat components retained gives the
separate pole and explicit evanescent finite term. The barred scalar
reduction keeps the two variable logarithms as independent tags
and handles repeated propagators. No amplitude is inferred from
Ward cancellation or fitted from samples.

In the signed source-engine normalization the five pole
coefficients are \((-2i,-6i,0,0,0)\); the explicit evanescent finite
coefficients are \((4i,4i,0,0,0)\).
The corresponding totals are \(-8i/\epsilon\) and \(+8i\), and the
barred rational finite term is \(-20i\). In addition the barred
answer has logarithms and a scalar triangle. Its triangle
coefficient, with the unit-power scalar integral removed, is
\[
 \frac{6iz^4+(-9+3i)z^3+(-29+169i)z^2
       +(-148-43i)z-202+791i}{4z^2-4z+26}.
\]
The exact logarithmic coefficients and all separate graph results
are in the receipt. The subtraction-scale log coefficient equals
the pole in each group, and the three external-scale log coefficients
sum to its negative. The direct fixed-kinematics reducer agrees
for every group at \(z=2\) and at a fresh point \(z=-1\).

With the [two previously calculated bulk partners](bmhv-bb-g3-variable-shape-fixed-bulk.md)
the entire ordinary bulk contribution for this projection is now
available on the variable shape. Its total pole is \(-4i/\epsilon\)
and its explicit evanescent finite term is \(+8i\), before adding the
upper and lower source diagrams. This is not the finite ordinary
Ward sum and does not close the remaining triangle, logarithmic or
rational source coefficients.

In the prepared replay worktree, run:

    OPENBLAS_NUM_THREADS=1 python check-bb-g3-variable-shape-moving-bulk.py

[Exact receipt](out/bb-g3-variable-shape-moving-bulk.json).
