# The nonlinear vector–ghost antifield vertex in the common standard gauge

Compute the one-loop relative coefficient \(b\) of the local vector gauge variation \(gb[V_\mu,c]\) in the [mixed gauge–rigid projector](mixed-gauge-rigid-curvature-projector.md), with \(b=1\) at tree level. Equivalently use exterior \(V_\mu^\ddagger,V_\nu,c\) in the source-free action at rigid ghosts zero. The auxiliary \(D\) and multiplier \(B'\) are retained. The result is a simplification special to canonical covariant \(\sigma=1\) and a **local** degree-zero jet. All momenta are generic before Taylor subtraction.

## 1. Four primitive assignments

A primitive one-loop graph at this field degree has either three cubic vertices or a cubic and a quartic, since each primitive vertex uses two cycle slots. The exterior \(V^\ddagger\) and \(c\) can only be supplied by cubic vertices; they cannot both come from one cubic, since it would have only one remaining slot. The pure \(V^4\) quartic cannot supply either. Thus there are three cubics, one distinguished by each exterior field.

In canonical unshifted coordinates use \(U=V^\ddagger Vc,\ H=D^\ddagger Dc,\ Y=V^3\). The exterior \(V^\ddagger\) vertex must be \(U\); its loop endpoints are \(V,c\). The exterior vector can be at \(Y\) (both loop endpoints vectors) or at \(U\) (both loop endpoints ghost/antifield). It cannot be at \(V\Lambda\Lambda\), since neither loop endpoint of the first \(U\) can connect to a gaugino. The exterior ghost can be at \(U\) or \(H\). The candidate \(c^\ddagger c c\) has an unpairable ordinary \(c^\ddagger\); \(\Lambda^\ddagger c\Lambda\) has an unpairable \(\Lambda^\ddagger\). There is no interaction carrying \(B'\). This gives exactly the four ordered-by-exterior-field families \((U,Y,U),(U,Y,H),(U,U,U),(U,U,H)\). A replay of the unshifted slot pairs excludes the other combinations. There is no finite-scale tree bridge in the 1PI vertex.

## 2. Pair each terminal vector ghost vertex with its auxiliary partner

The first, exterior \(V^\ddagger\) vertex is kept in unshifted coordinates. For the **interior antifield leg** at the vertex carrying exterior \(c\), one can equivalently use the shifted ghost interaction of the [same standard gauge](ghost-two-point-common-gauge.md). It is a way of writing the interior \(c-V^\ddagger\) and \(c-D^\ddagger\) covariances, not a change of the exterior coordinates. In Fourier rows \(k,p_c\), with \(c'(-k)\) and the exterior \(c(p_c)\), the sum of these two action vertices is
\[
 M_{1;k,p_c}=-ig T^m[k^\beta V_\beta^m(k-p_c)+\sigma D^m(k-p_c)] .
\]
The two vertices have the same color \(T^m\) and the same ordered odd factors \(c',c(p_c)\). Their relative sign therefore has no dependence on whether the third vertex is \(Y\) or \(U\). It is fixed instead by the actual \(c'Dc\) coefficient and the signed mixed covariance.

For either middle vertex configuration the other end of this bosonic line is an ordinary \(V_\alpha^m(\ell)\), \(\ell=p_c-k\). The terminal contraction in either dimension is exactly
\[
 \begin{split}
 &\big\langle V_\alpha^m(\ell)\,[k^\beta V^n_\beta(-\ell)+\sigma D^n(-\ell)]\big\rangle\\
 &\qquad
  =\delta^{mn}\big(k_\alpha+\sigma^2\ell_\alpha\big)\mathcal D_{\varepsilon,L}(\ell)
  =\delta^{mn}\big[(1-\sigma^2)k_\alpha+\sigma^2(p_c)_\alpha\big]\mathcal D_{\varepsilon,L}(\ell),
 \end{split}
\]
using \(\langle V_\alpha(\ell)D(-\ell)\rangle=+\sigma\ell_\alpha\mathcal D_{\varepsilon,L}(\ell)\). The common \(-igT^n\) of the action kernel and the common Wick sign may be placed outside the bracket. In DR replace the scalar profile by \(1/\ell^2\) and keep the full dimension in the contraction. Thus the \((U,Y,U)\) and \((U,Y,H)\) numerators cancel at the local zeroth jet, as do \((U,U,U)\) and \((U,U,H)\), **before angular or radial integration** at \(\sigma=1\). The three time profiles are identical within each pair. This statement does not depend on the sign of a closed ghost loop: the ghost path here has exterior ghost and antifield ends, and the paired terminal contraction involves the same odd ordering in each graph.

For generic nonzero \(p_c\) the paired numerator is proportional to \(p_c\); the unpaired graphs are logarithmic, so this gains one UV power. In particular after pairing there is no evanescent-times-pole residue and no finite local degree-zero mismatch. Nonlocal finite-momentum functions in that projection have a common regulator-removed limit with the generic Euclidean external data. The canonical finite-\(L\) local zeroth jet also vanishes; it follows by Taylor extraction at a fixed regulator, not by inserting zero momentum in an unregulated loop. This establishes
\[
 \delta b=0
\]
for the **ordinary** heat-minus-BMHV fixed-coordinate comparison in this gauge. No general-\(\sigma\) Taylor theorem or statement about other vertices is needed.

## 3. The mixed curvature Ward projection

The independently calculated relative coefficients are \(\delta a=K\) on \(\partial c\), \(\delta u=K\) on physical linear curvature and \(\delta v=3(H_2-H_3)/2=-\tfrac32\log(3/2)\) on the physical \(\xi VV\) gaugino curvature. These are the raw fixed-coordinate entries in the projector, not their restored values. The resolved local mixed residual is now
\[
 \delta v-\delta u-\delta b+\delta a=-\tfrac32\log(3/2).
\]
If the other three entries are held fixed, it would be canceled by \(+\tfrac32\log(3/2)\) on \(\delta v\) in this projection. If the prior quadratic transverse restoration \(+11/24\) on \(\delta u\) has already been made in the comparison, the required projected shift on \(\delta v\) instead includes an additional \(+11/24\), unless the other terms are also changed. Both statements concern the specified single mixed-gauge–rigid test, not the full nonminimal Slavnov–Taylor system, translation ghost normalization, or a unique finite restoring functional.

The [exact slot replay](replay-vector-brst-cubic-census.js) checks the four pairings before using the contracted cancellation.
