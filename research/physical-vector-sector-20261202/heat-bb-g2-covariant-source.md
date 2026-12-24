# Covariant-source bubbles at \(g^2\) in the physical heat-kernel calculation

This is a new calculation of the cubic part of the actual source, in
the physical standard unsplit \(G_0\) gauge of [Stage 31](../../stage31/oneloop/README.md).
The older triangle export and its log-lock test use a product of
**linear** letters. We retain that export and compute the missing source
part independently. We do not identify the Stage 31 trace and spinor
coordinates with the current BMHV matching coordinates.

Use \(\widehat f_{\rm lin}\) for the linear curvature and its
gaugino-antifield completion in the Stage 31 free columns. Their vector
part is \(i(\partial_{+\dot1}V_{+\dot2}-\partial_{+\dot2}V_{+\dot1})/2\).
The gauge-covariant completion adds \(ig[V_{+\dot1},V_{+\dot2}]/2\).
Thus the genuine cubic source for
\(\operatorname{tr}(\widehat f\,\widehat f)\) is exactly
\[
ig\,\operatorname{tr}\big([V_{+\dot1},V_{+\dot2}]\widehat f_{\rm lin}\big).
\]
The exact three-slot test verifies that its free BV variation cancels
the nonlinear bulk BV bracket of the quadratic source. There are
four nonzero ordered loop-color assignments on the tested spectator
placement, with 168 terms cancelling in each. This independently
checks the sign and normalization of the actual cubic vertex before
evaluating any loop.

## One-loop two-field output

The cubic source contributes already at order \(g^2\): attach it
to one cubic bulk vertex, leave one leg at the source and one at the
bulk vertex, and close the other two legs into a bubble. Include both
external spectator assignments and both positions of the marked
antibracket edge. This is a different topology from the bubble between
the quadratic source and a quartic bulk vertex. The all-vector
quartic source can contribute at this order only by a self-contraction;
it is zero because all four slots are \(V_+\), whose mutual propagator
vanishes in this gauge. The source has no conjugate field/antifield
pair for a cut tadpole.

| Quantity for the cubic-source bubbles | Result |
| --- | --- |
| Unmarked source logarithm | 25 nonzero local two-field coefficients |
| Free BV variation of that logarithm | 30 coefficients, exactly opposite to the legacy outgoing log-lock row |
| First cut | Zero summed numerator before integration, for each spectator position |
| Second cut | Zero summed numerator before integration, for each spectator position |
| Power-divergent source counterterms from the new bubbles | Zero |

All statements are at arbitrary local source transfer, not just the
integrated kinematics. The replay enumerates the color and leg
assignments with the inherited physical Wick maps, then integrates the
ordinary amplitudes. An example of the **ordinary** logarithm:
\(V_1(p_1)V_1(p_2)\), at \(p_1=(1,0,0,0)\), \(p_2=(0,1,0,0)\),
has coefficient \(-5/3\) in \(g^2\log(L/t_{\min})/(4\pi)^2\) with
ordered matrix colors \(E_{01},E_{10}\) and the Stage 31
\(+\operatorname{tr}\) source.

The older quadratic-source log lock reads as a free BV variation minus a
bulk bracket equaling the logarithm of the classical variation of the
linear source. In this row the old bulk bracket is zero. The new
ordinary source logarithm therefore cancels the lock's entire right-hand
side, giving a closed logarithmic input counterterm for the *covariant*
source. The outgoing classical source of this completed invariant
operator is zero. This is not a cancellation of
\(\log(3/2)\) in the raw triangle amplitudes: that finite triangle
logarithm survives in the off-shell representative. The explicit free
homotopy writes that logarithmic row as a free BV variation, with zero
free class. The rational triangle row is closed and has a nonzero free
class. The new bubbles add neither a rational cut nor a finite
\(\log 2\) cut. The historical bilinear bulk-restoring action is field-only
in this channel and has zero direct bracket with the quadratic source;
the branch-cut cancellation uses the one-loop bulk QME.

This fills the \(g^2\) nonlinear input-source and local Ward check in the
historical heat-kernel coordinates. It does not transport the finite
operator representative to the present Majorana-BMHV coordinate system
or compute the \(g^3\) and \(g^4\) heat-kernel diagrams. In particular one
must not use the linear-source outgoing logarithm as a counterterm for
the completed invariant source.

From **stage31/oneloop**, run
**python tree_completion_check.py**, **python covariant_bb_g2_bubble.py**,
then **python covariant_bb_g2_check.py**. The exact records include
both spectator assignments, both cut numerators, the full local source
logarithm, and the free Ward decomposition.
