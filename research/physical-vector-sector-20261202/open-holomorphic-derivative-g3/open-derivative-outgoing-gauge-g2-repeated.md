# Finite gauge-rotated outgoing partner at quadratic coupling

Use pure Majorana BMHV, \(d=4-2\epsilon\), Feynman gauge,
the chiral rigid ghost \(\xi=t\xi_0\), and
\(b_A=-(f_{++,A}+2it\lambda_A^{\ddagger-})/4\).
For the relative derivative
\[
  (\nabla_{+\dot1}b)_A b_B-b_A(\nabla_{+\dot1}b)_B
\]
this calculation concerns the ordinary **gauge** rotation of
both open indices, dressed by one shifted antighost–gaugino
vertex \(-i\bar\xi\gamma_\mu\lambda\,\partial^\mu c'\);
its full BMHV continuation is used inside the diagram.
Combine it with the separate
[rigid outgoing bubble](open-derivative-outgoing-rigid-g2-bubbles.md),
not with the incoming diagrams or the source counterterm.

There is one nonzero triangle topology at order \(g^2\),
with both orientations, a gaugino–vector cubic bulk vertex,
and the quadratic mixing. The exterior gaugino is attached
to the cubic vertex and the exterior vector is attached
to the source. The mixing carries zero transfer. At its
Grassmann ghost endpoint it must be connected to the
gauge-rotated source, and at its gaugino endpoint it must
be connected to the ordinary gaugino–vector vertex.
All cubic sequence alternatives were enumerated; none
gives another diagram. The quartic source paired with the
mixing alone is a one-route scaleless integral. No
restriction to zero insertion transfer is made.

## Bare amplitude in the normalization of the original outgoing replay

Let \(F_{ABC}=\kappa(T_A,[T_B,T_C])\). For input colors \(A,B\),
exterior gluino color \(C\), and exterior vector color \(D\),
the color factor is
\[
 F_{Axy}F_{Cxy}\delta_{BD}+F_{ADx}F_{BCx}
 -F_{Bxy}F_{Cxy}\delta_{AD}-F_{ACx}F_{BDx}
\]
(summed interior \(x,y\)). Multiply it by
\[
 i\big(q_{+\dot2}\bar\lambda_{\dot1}-q_{+\dot1}\bar\lambda_{\dot2}\big)
   \big(p_{+\dot2}V_{+\dot1}-p_{+\dot1}V_{+\dot2}\big)
\]
with \(q,p\) the independent gluino and vector momenta.
In units \(tg^2/(4\pi)^2\) the remaining amplitude is
\[
 \left(-\frac{q_{+\dot1}}{6}+\frac{p_{+\dot1}}4\right)
 \left(\frac1\epsilon-\gamma_{\rm E}+\log4\pi+\log\frac{\mu^2}{q^2}\right)
        -\frac{13q_{+\dot1}}{36}+\frac{p_{+\dot1}}2 .
\]
Multiply the whole expression by \(-1/4\) for the literal
relative \(b\) operator, as for the rigid bubble. In particular
for \(SU(2)\), \(F_{123}=1\), and \((A,B,C,D)=(1,2,1,2)\),
the color weight is \(1\) for this gauge triangle and
\(-3\) for the rigid bubble. The combined literal outgoing
amplitude has the displayed momentum–polarization factor times
\[
 \left(\frac{q_{+\dot1}}6-\frac{p_{+\dot1}}{16}\right)
 \left(\frac1\epsilon-\gamma_{\rm E}+\log4\pi+\log\frac{\mu^2}{q^2}\right)
       +\frac{43q_{+\dot1}}{144}-\frac{p_{+\dot1}}8 .
\]
The variable \(q^2\) is the Euclidean squared norm and
\(\mu\) is the DR scale. In this two-exterior channel the
bare outgoing sum is not zero off shell, though its external
gluino dependence has the indicated equation-of-motion factor.

## Separate Laurent contributions and checks

The shifted Schwinger variance is \(x(1-x)q^2\). With three
propagators sharing two routes, integrating the redundant
parameter gives weight \(x\) or \(1-x\) (the two cycle
orientations). The numerator degree is at most five.
Rank-zero terms appear with the inverse variance; the
appropriate endpoint numerator is zero separately on each
nonzero graph/color entry. Furthermore the integrated
reciprocal numerator is exactly divisible by \(q^2\).
Rank-two and rank-four Gaussian moments supply the ordinary
pole. Relative to the common factor above, the three
finite parts are respectively:
\[
 \begin{array}{c|c}
 \text{ordinary logarithmic weight and Gaussian constant}
   &-(16q_{+\dot1}-21p_{+\dot1})/36\\
 \text{rank-zero inverse variance after polynomial division}
   &-(q_{+\dot1}-2p_{+\dot1})/24\\
 \text{explicit evanescent BMHV numerator}
   &(3q_{+\dot1}-4p_{+\dot1})/24
 \end{array}
\]
Dropping the last line changes the finite result. The first
two lines were replayed by two exact weighted moment rules,
and independently by routed scalar reduction at two
nonexceptional off-shell momentum/spin/color choices.
A full-dimensional propagator Taylor check matches each
ordinary pole and each explicit evanescent entry of the
shifted Gaussian result; it does not stand in for the
ordinary finite calculation.

[Wick and shifted integral replay](replay-open-derivative-gauge-g2-repeated.py),
[routed comparison](check-open-derivative-gauge-g2-repeated.py),
[full graph table](out/open-relative-gauge-g2-repeated.json),
and [independent probe receipt](out/open-relative-gauge-g2-probes.json).
Use the engine and Python path of the
[three-leg outgoing replay](open-derivative-outgoing-gauge-pole.md).
The second check also uses the
[existing routed masters](bmhv-routed-finite-masters.py)
in the same directory. This result does not
include incoming counterterms, bulk sewings, or the
independent outgoing scheme conversion for arbitrary
derivative orders.
