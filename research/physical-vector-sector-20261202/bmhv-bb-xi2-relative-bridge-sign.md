# Relative sign of the two rigid-degree-two antifield sewings

This is a tree sewing check for the untwisted Majorana BMHV
calculation, not a determination of a one-loop core coefficient.
Use the fixed chiral rigid ray \(t\xi_0\), and distinguish the
independent coefficients \(A,B\) of the bulk \(t^2\) gaugino
equation terms
\[
 A\,\kappa(\lambda^{\ddagger-},
            \partial_{+\dot a}\bar\lambda^{\dot a})
 \;+\; gB\,\kappa(\lambda^{\ddagger-},
               [V_{+\dot a},\bar\lambda^{\dot a}]).
\]
Common loop factors have been stripped; do not assume \(A=B\)
in a direct graph computation.

At order \(g^3t^2\), sew the cubic term to the rigid-degree-zero
quadratic curvature source in
\(bb=\kappa(f_{++}+2it\lambda^{\ddagger-},
           f_{++}+2it\lambda^{\ddagger-})/16\).
It has a direct vector bridge. The bilinear term has no such
direct sewing: it must attach by a fermion line to the
ordinary gaugino current, and then by a vector line to
the same curvature factor. Both placements of the other
curvature at the source multiply these terms identically.
A different rigid degree at the source does not enter this
\(t^2\) pair, since the bulk core already supplies both rigid
ghosts.

In the \(e^{-S}\) convention write \(D_0\) for the
oriented Majorana free inverse propagator, \(P\) for its
covariance (\(D_0P=1\)), and \(gM(V)\) for the classical
ordinary current in the same inverse-propagator convention.
The ordinary action insertion contributes \(-gM(V)\).
Taking the adjacent internal fermion off shell therefore gives
\[
 A D_0P(-gM(V))=-AgM(V),\qquad
 \text{direct connection}=+BgM(V).
\]
An unamputated exterior fermion multiplies both by the same
external propagator. In Majorana notation the factor \(1/2\)
of the bilinear action is canceled by its two Wick assignments;
the inverse-propagator convention already includes them.
The chiral row corresponding to the external antifield is
selected **after** the opposite-chirality propagator is
contracted. This is not an exterior equation-of-motion
simplification.

Thus the residual common vector bridge in this channel is
proportional to \(B-A\). Both terms receive the same generic
vector bridge momentum, and independent source momentum can be
kept throughout. If \(A=B\), this pair of diagrams contracts
to zero even before adding the opposite restoring core.
If \(A\ne B\), the remainder is a diagnostic of the bare
bulk calculation, not an allowed change to the finite source
prescription. Other BV tensor structures, auxiliary legs and
finite source contacts are not constrained by this test.

The companion script implements the four-dimensional Clifford
and charge matrices, checks \(D_0(P\,p^2)=p^2\) and checks
the two signs for unequal and equal coefficients on
nonexceptional Cartesian data. The symbolic identity above
does not require the chosen momentum samples. Run the script
with Node and no other dependencies.

**Projected row check.** In the pinned pure-SYM BMHV calculation the
minus exterior antifield coefficients are both zero; the nonzero
restoring core uses the plus antifield. See the [direct spin and
mixing check](bmhv-bb-xi2-minus-antifield-selection.md). The
relative sewing identity applies on either row, using its own
free fermion inverse-propagator component.
