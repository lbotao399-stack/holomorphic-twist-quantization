# Explicit hatted finite term in the ordinary incoming \(g^3\) antifield amplitude

Use \(bb=\kappa(f_{++}+2it\lambda^{\ddagger-},
f_{++}+2it\lambda^{\ddagger-})/16\), with the same shifted BV
Feynman gauge and four-dimensional exterior polarizations as the
[ordinary source pole calculation](bmhv-bb-antifield-incoming-poles.md).
For the exterior \(\lambda^{\ddagger-},V,V\) channel, the entire
explicitly hatted finite primitive ordinary incoming term is
\[
 -\frac{g^2 C_{\mathrm{adj}}}{4(4\pi)^2}
  \frac{4it}{16}\,\kappa(\lambda^{\ddagger-},f^{(2)}_{++}),
 \qquad f^{(2)}_{++}=g[V_{+\dot1},V_{+\dot2}] .
\]
The coupling order is \(g^3\). This is not the finite
\(\overline{\mathrm{MS}}\) ordinary form factor in this channel:
it is only the term of the form \(d-4\) times a UV pole coming
from an explicitly hatted internal line. It is not the marked
\(s_1(bb)\) output.

## Exhaustion of hatted lines

The source curvature legs and the minus-gaugino-antifield rigid
terminal are barred; their neighboring edges are therefore barred.
As in the [two-antifield calculation](bmhv-bb-two-antifield-finite.md),
the rigid terminal has no mixed or hat–hat component on the
selected antifield row. In the ordinary diagrams with just two
barred vector exteriors, a hatted link can consequently occur only
between two neighboring ordinary cubic vertices. This permits
two topology types: the source-antifield two-cubic triangle
and the box with two linear source curvatures plus the rigid
terminal and an adjacent pair of ordinary cubics. A quartic
bulk vertex does not supply such a link in these shapes. A
ghost or gaugino loop would require a species change from the
curvature source, which the available ordinary vertices with
barred vector exteriors cannot provide.

## Triangle

At zero exterior Taylor degree, write \(A,B\) for the two null
Cartesian covectors selecting the source \(V_{+\dot1},V_{+\dot2}\),
and \(U,W\) for the exterior vector polarizations. Up to the
common vertex factor and orientation, the ordinary cubic end is
\[
 R_s(A,U)=2(U\cdot k)A_s-(A\cdot k)U_s-(A\cdot U)k_s .
\]
For a barred \(s\), angular averaging of \(R_s(A,U)R_s(B,W)\)
gives, as a coefficient of \(k^2\),
\[
 \big[2(A\cdot U)(B\cdot W)-4(A\cdot W)(B\cdot U)\big]/d .
\]
For a hatted \(s\) only the product of the last terms survives;
the coefficient is \((d-4)(A\cdot U)(B\cdot W)/d\).
The antisymmetric color contraction exchanges \(U,W\) with a
minus sign. Thus the barred and hatted contributions multiply
the same exterior wedge by \(6/d\) and \((d-4)/d\),
respectively. Relative to the independently computed \(+3/4\)
barred pole coefficient, \((d-4)/6=-2\epsilon/6\)
leaves the finite factor \(-1/4\). This isolates an actual
hatted line without assigning any difference to a finite
counterterm by convention.

## Box

At an ordinary cubic vertex with one internal hatted
polarization and the other two polarizations barred, only the
term with a hatted derivative and a barred metric survives.
The two adjacent cubics therefore supply two hatted loop
momenta. The two linear curvature factors supply the two
remaining barred loop momenta for the logarithmic residue.
Let \(X(k)=(A\cdot k)B-(B\cdot k)A\) be the linear
curvature covector. The relevant rank-four Gaussian moment
pairs the two hats with each other and the two barred factors
with each other; cross pairings vanish. The remaining barred
tensor is
\[
 \sum_{\mu=0}^3 X(e_\mu)\otimes X(e_\mu)
 = (A\cdot A)B\otimes B+(B\cdot B)A\otimes A
   -(A\cdot B)(A\otimes B+B\otimes A)=0 .
\]
This is an angular zero, not necessarily a pointwise zero of
the undressed box numerator. Terms of lower loop rank at
nonzero external transfer are UV finite; their explicit
hatted factor vanishes as \(\epsilon\to0\). Thus this box gives
no explicit hatted finite contribution.

## Direct replay

The literal Majorana-BMHV graph enumeration finds four
triangle attachments and eight box attachments per allowed
ordering, with two such orderings. The box terms vanish
after the angular contraction. Both surviving triangle
records agree in Gaussian-rational arithmetic with the
reported coefficient for every color and polarization
entry in \(SU(2)\) and \(SU(3)\), including 12 and 108
nonzero coefficients respectively. A rank-three adjoint
trace reduces to the antisymmetric structure constant and
quadratic Casimir, so the triangle color reduction does
not require an \(SU(N)\)-specific higher Casimir.

```sh
dir=research/physical-vector-sector-20261202
OPENBLAS_NUM_THREADS=1 python "$dir/replay-bmhv-bb-antifield-hat-finite.py" stage25 >/tmp/bb-one-antifield-hat.json
node "$dir/check-bmhv-bb-antifield-hat-finite.js" "$dir/replay-bmhv-bb-stage36-exact.js" /tmp/bb-one-antifield-hat.json
```

This result leaves the finite barred form factors, the marked
BV source partner, and the restored bulk bridge amplitudes
as distinct calculations.
