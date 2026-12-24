# Finite incoming two-gaugino triangle at \(g^2\)

Use the open-input-color relative derivative
\[
 (\nabla_{+\dot1}b)_A b_B-b_A(\nabla_{+\dot1}b)_B,\qquad
 b_A=-(f_{++,A}+2it\lambda_A^{\ddagger-})/4
\]
in Lorenz–Feynman Majorana BMHV with \(d=4-2\epsilon\) and
the fixed chiral rigid ghost \(\xi=t\xi_0\).
The incoming composite in this note is at rigid degree zero.
The two external gauginos belong to the ordinary composite
amplitude, before applying the rigid transformation to either
external slot. This is not an outgoing insertion.

## Diagram and Laurent pieces

The primitive graph is the two linear-curvature slots, with
the relative plain derivative at the source, attached to two
ordinary gaugino–vector vertices. The internal vector lines
join the source to the bulk vertices, and the internal
gaugino line joins the bulk vertices. Both external gauginos
are at the bulk vertices. For a cubic source and one ordinary
cubic vertex there is no compatible two-gaugino cycle;
a quartic source has no gaugino leg. Thus the triangle
is the only 1PI graph in this incoming species at this
order. No reduction to zero insertion transfer is made.

The complete local pole and explicit hat finite part
both vanish: full-dimensional propagator Taylor
expansion and independent shifted-simplex methods
give empty graph tables on all physical exterior
spin, color and momentum coefficients. That fact
does **not** imply a zero ordinary finite amplitude.
Exact routed scalar reduction at three distinct
momentum geometries retains a nonzero scalar triangle
and virtuality logarithms.

For example, let the Cartesian exterior gaugino momenta be
\((1,0,2,1)\) and \((2,1,0,-1)\), the spin polarizations
\(\lambda_+,\bar\lambda_{\dot1}\), and the colors \(SU(2)\)
\((A,B,C,D)=(1,2,1,2)\) with \(F_{123}=1\). The exact
ordinary finite coefficient, in units \(g^2/(4\pi)^2\)
in the Stage 36 curvature-source normalization, is
\[
 \left(-\frac{492}{35}+\frac{456i}{175}\right)
  I_3(6,6,14)
 +\left(\frac{1459}{420}-\frac{1657i}{2100}\right)
   \log\frac{14}{6}
 +\frac97+\frac{4i}{105}.
\]
Here \(I_3(a,b,c)\) is the massless Euclidean scalar triangle,
with the factor \(1/(4\pi)^2\) removed, for the three
squared pairwise momentum-route distances \(a,b,c\).
Equivalently it is the simplex integral of the reciprocal
Schwinger variance with these distances. Multiply by
\(-1/4\) for the literal \(b\) source, as in the
[outgoing rigid bubble](open-derivative-outgoing-rigid-g2-bubbles.md).
The sign is reversed at the same kinematics if the two
exterior colors are exchanged without exchanging the
exterior spin and momentum. Exchanging the entire
exterior slots gives the fermionic minus sign.

Across three geometries, the four pure-spin assignments
\((\lambda_\pm,\bar\lambda_{\dot1,\dot2})\)
were each evaluated at two ordered probes with nonzero color weights.
The \(\lambda_+\) probes have a nonzero triangle
coefficient; the corresponding \(\lambda_-\) probes
gave zero. The third geometry has all three virtualities
different rather than two of them equal. The script
also checks that the linear rigid variation has a nonzero
\(\lambda_+\) component in the first geometry:
with the first momentum and Cartesian polarization
\((1,0,0,0)\), the two left-handed curvature coefficients
are \((i,-2)\) in the replay conventions. The dotted
coefficients are zero. Thus the \(\lambda_+\) loop
feeds the ordinary \(\lambda V\) Ward sum even though
the two-gaugino residue is zero.

These are fixed-kinematic checks of the ordinary finite
part. They neither determine its full general-momentum
tensor nor establish the cancellation with the other
incoming, outgoing and bulk channels. They identify one
nonlocal finite contribution that must be included.

[Exact graph replay](replay-open-derivative-g2-incoming-two-lambda.py)
and [probe receipt](out/open-relative-g2-incoming-two-lambda.json).
Use the pinned engine and Python path of the
[three-leg outgoing replay](open-derivative-outgoing-gauge-pole.md).
