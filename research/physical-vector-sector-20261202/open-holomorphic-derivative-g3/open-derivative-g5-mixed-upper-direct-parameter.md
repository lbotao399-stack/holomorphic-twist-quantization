# Direct parameter audit of a finite BMHV mixed incoming route

The [upper mixed packet](open-derivative-g5-ordinary-mixed-upper-local.md)
has vanishing UV pole and explicit hatted finite term. This audit
tests a **nonzero barred finite integral** in the fixed SU(2)
projection, separately from the reduction into scalar masters.

Take the route with shifts
\[
(0,0,0,0),\ (0,1,0,2),\ (0,2,0,3),\ (1,1,1,3),\
(2,2,-1,4),\ (3,2,1,4),
\]
where the fifth shift has power two. The selected first vector-antifield
placement has 389 exact numerator monomials after grouping and
choosing one orientation. The other orientation is not counted a
second time in this audit. The
[exact input and reduction](open-derivative-g5-mixed-upper-finite-sample.json)
contain the full polynomial, the 15 box and 20 triangle coefficients
encoded in its finite Laurent term, and the master geometries.

## Direct integral

For the six distinct shifts \(r_i\), put all the denominators in one
Schwinger simplex and use
\(\Delta=\sum_{i<j} x_i x_j |r_i-r_j|^2\).
The parameter of the squared denominator appears once as an extra
weight in the simplex measure. The loop integral is evaluated by
translating and then taking Cartesian Gaussian moments of the
original numerator. For Gaussian contraction order \(j\), the
radial factor is \(\Gamma(5-j)\Delta^{j-5}\). The numerator is
translated to the soft point in exact arithmetic before numerical
quadrature. No inverse-propagator pinches or master recurrence enter
the direct calculation.

The quadrature splits by the largest and second-largest simplex
coordinates. Use unnormalized coordinates \(1,q,qy_1,\ldots,qy_4\)
with all five integration variables on the unit interval, and divide
by their sum. The chart Jacobian is \(q^4\) divided by the sixth
power of that sum. This makes the common soft scale explicit.
The reduced value is evaluated with independent scalar-simplex
quadrature. At direct quadrature order 15 and scalar master order 30 the two
evaluations differ by \(3.13\times10^{-11}\) or less, in signed curvature-source units \(g^5/(4\pi)^2\).
The finite value for this routed tensor is about
\(-0.000730011+0.003393658i\) in those units. This is **one route**, not
the full vector-antifield or shifted-antighost amplitude and not
the one-loop supercharge.

    python check-open-derivative-g5-ordinary-mixed-upper-parameter.py open-derivative-g5-mixed-upper-finite-sample.json out/direct-audit.json --orders 6 9 12 15

[Quadrature receipt](open-derivative-g5-mixed-upper-finite-numerical-receipt.json).

## Local vanishing also holds at lower topology

The upper power count extends to the remaining ordinary **linear**
mixed incoming cycles made from the same pure-vector source, the
single ghost–gluino mixing, and the ordinary cubic or quartic
vertices. It does not cover other BV replacements or the nonlinear
incoming terms. Let \(p\) be the power of \(g\) at the source and
\(q\) the number of quartic Yang–Mills vertices. Write \(a=1\) when
the single vector-antifield vertex is present and \(a=0\) for the
shifted-antighost replacement. If there are \(N\) propagators
with multiplicity, the topology and coupling count give
\(N=7-p-q\). A source of order \(p\) has \(3-p\) derivatives.
The remaining cubic vertices contribute at most one derivative
apiece after counting the Majorana propagators, but the
vector-antifield vertex has none. The mixing contributes one.
The resulting loop numerator degree is at most
\[
3-p+(N-2-q-a)+1=2N-5-a<2N-4.
\]
The loop is therefore UV convergent, including all explicit hatted
components. Every nonempty subset sum of the five fixed exterior
momenta is nonzero, so the valence-two mixing is the only repeated
shift. Its derivative supplies the same soft zero as at upper
topology. Therefore the barred pole and explicit hatted finite term
vanish at **every topology within these two linear mixed incoming
replacements** in the fixed probe. Their barred finite terms still
have to be computed.

[Vertex and subset-sum audit](open-derivative-g5-mixed-all-topologies-degree-receipt.json).
