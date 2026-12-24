# Open first relative derivative: incoming gluino-antifield amplitudes and triangle cancellation

Consider the literal source
\[
 (\nabla_{+\dot1}b)_A b_B-b_A(\nabla_{+\dot1}b)_B,\qquad
 b_A=-\tfrac14(\bar f_{++,A}+2i\lambda_A^{\ddagger-}).
\]
These are ordinary 1PI incoming source amplitudes with one exterior
gluino antifield and one exterior vector, in the untwisted Majorana
\(d=4-2\epsilon\) convention. All values below use the same signed
curvature-source engine as the [incoming vector graphs](open-derivative-incoming-g2-two-vector.md)
and the [vector antifield/antighost pair](open-derivative-incoming-g2-vector-antifield.md).
They strip \(t g^2/(4\pi)^2\), with \(t\) the rigid ghost coefficient.
The literal source has the additional overall factor \(-1/4\).
All exterior momenta flow into the graph; the source insertion carries
nonzero momentum transfer.

## Wick calculation and antifield signs

There are three families at this coupling and rigid-ghost order.

1. The minus gluino antifield is an exterior spectator at the source.
   The two vector propagators connect the nonlinear curvature or the
   derivative connection to an ordinary cubic Yang--Mills vertex with
   one exterior vector. The two open color slots are kept distinct.
2. The exterior antifield is at the ordinary rigid-curvature vertex
   \(\lambda^\ddagger \delta_\xi\lambda|_{V^2}\); both vector
   propagators connect it to the nonlinear vector source. The vector
   is exterior at the source.
3. The source is quadratic in the linear curvatures. The ordinary
   rigid-curvature antifield vertex and the ordinary Yang--Mills cubic
   vertex make the other two corners of a triangle; the latter carries
   the exterior vector. Both cycle orientations are counted.

A linear antifield vertex cannot lie on the primitive cycle with an
exterior antifield. A cubic gauge gluino-antifield vertex would need a
ghost line ending on the rigid antighost--gluino mixing and a fermion
line. Even with one additional cubic vertex it cannot connect those
two ends to the two source vector lines and retain the required
exterior vector. No gauge gluino-antifield graph has been substituted
for the curvature vertex.

The ordinary rigid-curvature vertex is constructed in the full barred
spin basis: both undotted antifields are retained, and the two dotted
curvature components are zero for this fixed rigid ghost. The source
spectator is genuinely the minus component, not the auxiliary field.
Sew the exterior antifield into the unscaled free Euler row
\(i C_4\bar\gamma^\mu p_\mu\) for the exterior gluino momentum \(p\).
The sign also cancels the independent linear rigid variation of the
tree curvature, with its fixed source antifield coefficient. The
minor sign issue matters: no term is assigned from a target Ward
cancellation. The exact barred tensor reduction is checked against a
separate scaled Taylor angular contraction in dimension \(d\),
including its explicit hatted finite entries. This new antifield sector
has zero explicit hat term at the tested projections; the total
incoming field/antifield sum does not.

## Cancellation with the independently computed incoming partners

For \(SU(2)\) with \(f_{123}=1\), use
\((A,B,\lambda,V)=(1,2,2,1)\), the vector momentum \(q=(1,0,2,1)\)
and polarization \((1,0,0,0)\). Keep both separately chosen gluino
momenta \(p=(2,1,0,-1),(1,-1,1,3)\) and both dotted components.
The minus-antifield pole before sewing agrees at both momenta with
the earlier [general-color pole](open-derivative-incoming-antifield-quadratic.md).

For example, at the first momentum and first dotted component the
scalar triangle \(I_3(6,6,14)\) has coefficient
\[
 \frac{4837+9699i}{350}
 \quad\text{before the gluino-antifield sewing},\qquad
 -\frac{4837+9699i}{350}
 \quad\text{from the gluino-antifield sewing}.
\]
Here the three arguments of \(I_3\) are the squared exterior
virtualities in the routed massless master basis. The cancellation
holds at all four projections, including the distinct virtualities
\((6,12,30)\), without taking zero insertion transfer. The assembly also
verifies that every surviving nonpolynomial term is a single logarithm
of the **gluino** virtuality \(p^2\), with coefficient equal to the
incoming simple pole. Logs of the transfer and independent vector
virtuality are absent. At the first projection the resulting incoming
subtotal, **including** its explicit hat term, is
\[
 \left(-\frac{13}{6}+\frac{11i}{6}\right)
 \left(\frac{1}{\epsilon}+\log\frac{\mu^2}{6}\right)
 -\frac{341}{72}+\frac{127i}{72}.
\]
The subtraction scale is in the same measure as the earlier incoming
graphs. The explicit hat contribution to the final constant is
\(1/40-3i/10\), from a different family.

This is the incoming source side of one color/polarization
family, not yet the full one-loop differential. The bulk brackets,
the separately computed outgoing source partner, and the source
prescription must still be combined to isolate the local term.
The report does not claim general kinematics or a matching to
the holomorphic twist.

[Exact unsewn and sewn graphs](out/open-relative-g2-incoming-gluino-antifield.json) ·
[Incoming assembly at four projections](out/open-relative-g2-incoming-ward-assembly.json).

    OPENBLAS_NUM_THREADS=1 python replay-open-derivative-g2-incoming-gluino-antifield.py out/open-relative-g2-incoming-gluino-antifield.json
    python check-open-derivative-g2-incoming-ward-assembly.py
