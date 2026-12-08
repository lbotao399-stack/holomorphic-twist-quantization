# Ordinary incoming two-vector diagrams for the open relative derivative

Use massless Feynman-gauge Majorana BMHV with \(d=4-2\epsilon\)
and the chiral rigid ghost \(\xi=t\xi_0\).
The source is the open-color relative derivative
\((\nabla_{+\dot1}b)_A b_B-b_A(\nabla_{+\dot1}b)_B\),
with \(b_A=-(f_{++,A}+2it\lambda_A^{\ddagger-})/4\).
This calculation isolates the **rigid-degree-zero incoming
two-vector source amplitude**, then applies the linear
\(V_\mu\)-to-gaugino transformation to one exterior leg.
It is neither the gauge-rotated outgoing partner nor the
full linearized Ward bracket (which includes antifield
and gauge-fixing channels).

The three possible non-scaleless graph families are:

1. A triangle with both linear curvature slots at the
   source and two Yang–Mills cubic vertices.
2. A bubble with the same quadratic source and one Yang–Mills
   quartic vertex, with possible independent nonzero transfer
   between the two vertices.
3. A bubble with one nonlinear curvature or connection
   at the derivative source and one Yang–Mills cubic vertex.

A graph whose ordinary exterior legs are all at the source
has one scale-free loop route and is set to zero only after
this route check. In particular the quartic bulk bubble is
checked with the transfer (p+q), not treated as scaleless. Ghost and gaugino ordinary vertices cannot
give a compatible pure-vector source/pure-vector output cycle
at this coupling: each corresponding two-cubic cycle with
two source-to-bulk vectors would leave ghost or gaugino
exterior slots. The exact Wick enumerator includes these
as negative controls. No pole cancellation is used to build
any numerator.

In fact the quartic bulk bubble is zero before the Laurent
limit. Its bulk vertex has no derivative. All loop-momentum
dependence in its numerator is in the source's two
holomorphic linear curvatures and relative derivative.
After the Schwinger shift, any surviving Wick contraction
of loop momenta would pair two components of the same
isotropic holomorphic plane, and is zero. The
momentum-independent residue of the shifted numerator is
a constant exterior tensor times
\(x(1-x)(1-2x)\), with \(x\) the bubble parameter. Its
weight depends only on \(x(1-x)(p+q)^2\), where \(p,q\)
are the exterior momenta, and is invariant under
\(x\mapsto1-x\). This proves the null for general physical
exterior data. The independent reduced integrals use the
nonzero transfer \(p+q\) and also give zero at every probe.

## No lower one-antifield contribution to the nonlinear Euler sewing

Since the input colors are open, a one-exterior source
cannot be dismissed by color. At order \(g\), the
only non-scaleless candidate with one exterior
gaugino antifield is the quadratic relative source
attached to the ordinary supersymmetry antifield
vertex \(\lambda^\ddagger \Sigma^{\mu\nu}\xi[V_\mu,V_\nu]\).
The nonlinear source with an antifield at the insertion
can only give a scaleless one-vertex tadpole; the
linear antifield action term has one dynamical leg
and cannot lie on the cycle. The ordinary gauge
antifield vertex and the shifted quadratic mixing
cannot connect a ghost or gaugino to either of the
source's vector legs at this order.

For the surviving candidate, let \(u_\mu(k)\) denote
the linear holomorphic curvature tensor as a function
of its momentum \(k\); its dependence is linear in
\(k_{+\dot1},k_{+\dot2}\).
After the common Schwinger shift the antisymmetric
bulk spin matrix annihilates the \(u(k)u(k)\) and
\(u(p)u(p)\) terms, with \(p\) the antifield exterior
momentum. Only a factor linear in \(u(k)\) and \(u(p)\)
survives. The relative derivative gives a term
constant in \(k\) and a term proportional to \(k_{+\dot1}\).
The former is odd; the latter has zero isotropic
Gaussian contraction because both \(+\dot1\) and
\(+\dot2\) are in the same isotropic plane
(the left spin contraction has \(\epsilon_{++}=0\)).
The vector endpoints are barred, so this holds
with the full \(d\)-dimensional Gaussian at fixed
regulator. Thus this bubble is exactly zero, not
merely pole-free. The [one-antifield check](check-open-derivative-incoming-one-antifield.py)
also integrates two nonzero raw numerator probes
to zero using routed reduction.

## A finite result at independent exterior momenta

Take \(SU(2)\) with \(F_{123}=1\) and ordered source, vector
and gaugino colors \((A,B,C,D)=(1,2,1,2)\).
The Cartesian vector and gaugino momenta are
\((1,0,2,1)\) and \((2,1,0,-1)\); use vector polarization
\((1,0,0,0)\) and exterior \(\bar\lambda_{\dot1}\).
The second vector in the incoming graph is evaluated on
the linear rigid transformation
\(i\,\xi_0^T C_4\bar\gamma_\mu\lambda\).
Coefficients below are in the same Stage 36 curvature-source
units as the [incoming two-gaugino amplitude](open-derivative-incoming-g2-two-gaugino.md)
(\(tg^2/(4\pi)^2\)); multiply by \(-1/4\) for literal \(b\).

- The ordinary pole is \(55/6-55i/3\).
- The explicit evanescent finite part is \(1/40-3i/10\).
- The scalar triangle coefficient in the ordinary finite
  part is \((4393+13407i)/350\), for the virtualities
  \((6,6,14)\). The ordinary finite part also includes
  logarithms and a rational constant, separately recorded
  in the receipt.
- On applying the other linear field replacement to
  the incoming two-gaugino triangle, add its scalar triangle
  coefficient to the previous one; the two linear field
  graphs give \((3481+8487i)/350\). The nonlocal
  coefficient **does not cancel within these two field
  sewings**. Dropping the antifield and gauge-fixing parts
  of the bracket cannot produce the full local answer.

The routed reduction matches a separate full-dimensional
local propagator Taylor pole for every nonzero topology.
The latter also sums the contractions with explicit hatted
loop momentum and hatted metric, on the physical exterior
projection. The integral uses generic nonexceptional
kinematic probes, including a second geometry with
three distinct virtualities. The checks are fixed at
these momenta, polarizations and colors, not a proof
of the general full \(\lambda V\) Ward identity.

[Replay](replay-open-derivative-g2-incoming-two-vector.py)
and [exact graph receipt](out/open-relative-g2-incoming-two-vector.json).
Use the same Python path and pinned engine as in the
[earlier outgoing replay](open-derivative-outgoing-gauge-pole.md).
