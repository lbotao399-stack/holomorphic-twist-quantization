# Open first relative derivative: ordinary vector-antifield and antighost pair at g²

Consider the literal insertion
\[
(\nabla_{+\dot1}b)_A b_B-b_A(\nabla_{+\dot1}b)_B,
\qquad b_A=-\tfrac14(\bar f_{++,A}+2i\lambda_A^{\ddagger-}),
\]
with open source colors and nonzero source transfer. This is the incoming
one-loop pair with one exterior dotted gluino and either a vector antifield
or an antighost, before summing the other Ward terms. Values below use the
signed curvature-source engine normalization of the companion
[two-vector calculation](open-derivative-incoming-g2-two-vector.md),
strip \(t g^2/(4\pi)^2\) with \(t\) the rigid-ghost coefficient, and must
be multiplied by \(-1/4\) for the literal insertion above.

The ordinary cycle is the quadratic two-curvature part of the insertion,
the ordinary \(V\lambda\lambda\) vertex with exterior gluino,
the quadratic \(c^\prime\)–gluino rigid-ghost mixing,
and either \(g f^{abc}V^b_\mu c^c V^{\ddagger a}_\mu\) or the ordinary
antighost vertex \(g f^{abc}c^{\prime a}\partial_\mu(V^b_\mu c^c)\).
The other edges into the insertion are both vector propagators.
The quadratic mixing carries no exterior momentum; its two incident
propagators repeat one loop route. The exterior gluino cannot be taken
at that mixing in a primitive one-particle-irreducible ring. At this
coupling and rigid-ghost order the required two cubic vertices exhaust
the coupling budget, so nonlinear-curvature and connection source terms
do not occur in this pair.

Let \(p\) be the incoming gluino momentum, \(q\) the incoming vector
antifield or antighost momentum, and \(v\) the vector polarization after
tree sewing. The independent Wick runs visit all six orderings of the
three ordinary vertices and retain the two ring orientations. The
explicit derivative at the exterior antighost vertex is \(-i q_\mu\).
Moving the odd exterior antighost past the odd internal ghost gives
one more minus sign. Thus the unsewn antighost amplitude is the
unsewn vector-antifield amplitude evaluated on \(i q_\mu\). The hat
component of this exterior derivative is zero; this replacement does
not discard internal hatted terms. In the signed action and with the
odd gluino first, the two sewn amplitudes use \(-q^2 v_\mu\) for
the vector antifield and \(-i(q\cdot v)\) for the antighost. Their sum
is the vector-antifield integrand evaluated on
\(-q^2 v_\mu+q_\mu(q\cdot v)\). The separately contracted routed
numerators verify this equality coefficient by coefficient, before
reduction or integration.

For \(SU(2)\) with \(f_{123}=1\), the ordered colors
\((A,B,\lambda,V)=(1,2,2,1)\), \(q=(1,0,2,1)\),
\(p=(2,1,0,-1)\), and \(v=(1,0,0,0)\), choose the first dotted gluino
component. The finite sum of this pair is
\[
 \frac{678+606i}{175} I_3(6,6,14)
 - \frac{1607+12689i}{4200}\log(14/6)
 - \frac{47}{70}+\frac{53i}{210}.
\]
Here \(I_3(a,b,c)\) is the Euclidean massless scalar triangle in the
finite routed master normalization with squared exterior virtualities
\(a,b,c\). There is no pole, subtraction-scale logarithm, or explicit
hat finite term at the tested projections. Zero UV residue is checked
with integer-scaled Taylor angular contraction in the full regulator.
An additional check divides each degree-five barred numerator exactly
by the barred squared norm of the repeated route. The four-dimensional
quotient has degree at most three. Pinching the full propagator rather
than its barred part leaves a remainder with the hatted squared loop
norm times that quotient. This remainder is soft integrable and its
only possible finite residue is \(-1/12\) times the Cartesian
quadratic trace of the quotient after the weighted mean simplex shift.
That trace vanishes on each route at the checked projections. The
pinched triangle evaluation then reproduces the full repeated-route
value in exact arithmetic, rather than assuming the barred inverse
propagator is the \(d\)-dimensional one.

The pair is not zero: in particular it does not cancel the remaining
triangle in the field-only two-vector and two-gluino subtotal.
The external minus gluino antifield vertex, remaining bulk/source
brackets and finite subtraction still have to be assembled separately.
No part of the pair was inferred from a marked or twisted result.

[Exact four-probe receipt](out/open-relative-g2-incoming-vector-antifield.json).

    OPENBLAS_NUM_THREADS=1 python replay-open-derivative-g2-incoming-vector-antifield.py out/open-relative-g2-incoming-vector-antifield.json
    OPENBLAS_NUM_THREADS=1 python check-open-derivative-g2-incoming-vector-antifield-pinch.py
