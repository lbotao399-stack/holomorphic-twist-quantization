# Physical heat-kernel bb at order g³: cubic source and quartic bulk

This is the second source-containing bubble family in the unsplit physical
standard gauge. The cubic part of the plus-trace source is
\(ig\,\operatorname{tr}([V_{+\dot1},V_{+\dot2}]\widehat f_{\rm lin})\);
the bulk vertex is
\(-g^2\operatorname{tr}([V_\mu,V_\nu][V_\mu,V_\nu])/4\), summed over
\(\mu,\nu\). The ordinary amplitude has weight \(-1/2\). A marked line
requires a field and its conjugate antifield. The source has no vector
antifield and the bulk vertex has only vectors. Hence both marked
contractions vanish individually, at the contraction stage, for
each choice of spectator, and for arbitrary colors. This is not a
cancellation between marked integrals.

For each of the three attachments, the spectator at the source has
momentum \(r\), and the pair at the bulk vertex has total momentum
\(p\). The bulk vertex is derivative-free; the division of \(p\)
between these two packets is unconstrained and does not enter the
answer. The edges carry \(q,q-p\); \(p+r\) need not vanish.

## Ordinary local logarithm

Use the Stage 31 \(E_{01},E_{10},E_{00}\) exterior test. Let \(C\)
be the spectator color, and \(A,B\) the colors of the two bulk
vectors, taken in increasing packet order. Denote their Cartesian
polarizations by \(X,Y\), and the spectator vector polarization by
\(Z\) (zero for an antifield packet). Define
\(X_{+\dot1}=-iX_0+X_3\) and \(X_{+\dot2}=X_1-i X_2\), with the
same projections for \(Y,Z\). For a vector \(w\), define
\(f_{++}^{\rm lin}(w,Z)=(w_0+iw_3)Z_{+\dot2}
-i(w_1-iw_2)Z_{+\dot1}\).
Then the complete ordinary ultraviolet log coefficient for that
attachment, in historical \(g^3/(4\pi)^2\) units, is
\[
-6i\,\operatorname{tr}(C[A,B])
 (X_{+\dot1}Y_{+\dot2}-X_{+\dot2}Y_{+\dot1})
 \left[\lambda^{\ddagger-}_{\rm H}
       +\frac{i}{2}f_{++}^{\rm lin}(r-p/2,Z)\right].
\]
Here the antifield polarization is one in the antifield packet and
zero in a vector packet. This is a compact fit-free rewriting of the
exact \(\mathfrak{gl}_2\) components, not a group-general result for
the ordinary graph. For example, take \(C=E_{01}\), \(A=E_{10}\),
\(B=E_{00}\), a spectator gaugino antifield, and bulk Cartesian
polarizations \(X_0=Y_1=1\) with all other components zero. The
coefficient is \(-6\) in the stated units.

The full contractions give 40 nonzero ordinary coefficients for
each attachment and no power term. The loop momentum drops out
already in the color-summed numerator in each attachment. As an
independent extraction of its logarithm, the unmarked Gaussian
mean is \(q=xp\); the radial logarithm carries the uniform simplex
measure \(dx\) for \(0\le x\le1\). The runner checks this reduction
and checks the expanded quartic vertex against the shared BV engine
on three nonzero color assignments. The compact identity replay
covers all 240 Cartesian and antifield components, including zero
components. A second replay, using the independent trace expansion
\(\operatorname{tr}([U,V]^2)=2\operatorname{tr}(UVUV-UUVV)\) and
two Euclidean vector pairings, reproduces all 48 antifield
components. All replays are exact, not floating-point integrations.

This coefficient feeds the ordinary input source logarithm. It is
not the finite amplitude, a finite BMHV transport term, or the
renormalized \(g^3\) Ward row. Combine it with the
[quartic-source bubble](heat-bb-g3-quartic-source.md), the remaining
triangle and box families, and their Ward counterterms before
comparison.
