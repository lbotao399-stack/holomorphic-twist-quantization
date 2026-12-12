# Two ordinary BMHV bulk partners on the variable rank-three shape

Retain the [variable shape and source](bmhv-bb-g3-variable-shape-upper-boxes.md):
\(p=(1,0,2,0),q=(0,1,0,1),r=(z,-1,1,2)\), the two rigid ghosts, and
ordered exterior \(SU(2)\) colors \((1,2,3)\) for
\(\bar\lambda(p),\lambda^{\ddagger-}(q),V(r)\).
All coefficients here use the signed source-engine normalization.
They are not the sum of the ordinary Ward amplitude.

## The vector-spectator bulk group

The ordinary cubic loop in this group carries only \(p,q,-p-q\).
The vector of momentum \(r\) is attached to the source by its linear
curvature. Use
\(V_a=V_0+iV_3,\ V_b=V_1-iV_2\), and define
\(F(r,V)=(r_1-ir_2)V_a-(r_0+ir_3)V_b\) with the pinned tree sign.
Writing \(I_3(2,5,7)\) for the scalar massless triangle at those three
squared invariants, the result for the dotted component \(j=1,2\) is
\[
 F(r,V)\left[-(1+ji)I_3(2,5,7)
           +\frac32\log\frac75+\frac{3ji}{5}\log\frac27\right].
\]
The sum has zero pole, zero explicit evanescent term and no separate
rational finite term. The phase and the formula are verified on the
eight Cartesian geometry-0 rows. A direct replay at
\(r=(-1,-1,1,2),V=(1,2,-1,1),j=2\) also agrees coefficient by
coefficient after evaluation, with no use of the Ward cancellation.
Because only the tree coefficient changes with \(r\), the result
holds for the entire \(z\) family and any external vector polarization.

## The quadratic bulk partner

The relevant nonlinear tree source is the cubic term with
\(\lambda^{\ddagger-}\) and the commutator in the curvature. It has
no derivative; the replay checks this directly in the pinned source
and computes the graded tree slot contractions. The quadratic bulk loop
has \(p^2=5\); it multiplies the tree by the ordinary
\(1/\epsilon+\log(\mu^2/5)+2\) bubble factor, with no separate hat term.
In the signed normalization the resulting coefficient of the bubble
factor is
\[
\begin{array}{c|rrrr}
 &V_0&V_1&V_2&V_3\\\hline
\bar\lambda_{\dot1}&0&4i&4&0\\
\bar\lambda_{\dot2}&-4&0&0&-4i
\end{array}.
\]
At the second fixed geometry the same matrix multiplies the factor
with the there-current \(p^2\). Thus both bulk groups above are
available independently of any variable-\(z\) upper reduction.
The cubic group in which the **antifield** is the spectator, and
the rest of the ordinary finite sum, are not calculated here on
the variable shape.

## Triangle support checks

Neither lower-source nor bulk packets support the triangle with
distances \((q^2,r^2,(q+r)^2)\) or the one with distances
\(((p+q)^2,r^2,(p+q+r)^2)\) on this row. The lower source contains only
the two merges \(p+r\) and \(q+r\); the bulk spectator is either
the vector or the antifield. In both committed polarization matrices,
the script checks zero lower/bulk support and checks each sum of
actual upper coefficients independently, producing 32 exact checks.
This identifies two upper-only targets. It is not yet a symbolic
\(z\)-dependent evaluation of either upper triangle.

In the prepared worktree:

    OPENBLAS_NUM_THREADS=1 python check-bb-g3-variable-shape-fixed-bulk.py

[Exact receipt](out/bb-g3-variable-shape-fixed-bulk.json).
