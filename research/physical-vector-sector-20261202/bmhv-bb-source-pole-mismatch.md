# An off-shell finite-subtraction regression for the two-b source

Fix the physical Lorenz–Feynman BMHV projection on the chiral
rigid ghost \(\xi=t\xi_0\), and the literal contraction
\(bb=\kappa(\widehat f,\widehat f)/16\), with
\(\widehat f=f_{++}+2it\lambda^{\ddagger-}\).
Write \(f_{++}^{(2)}=g[V_{+\dot1},V_{+\dot2}]\) for the nonlinear
part of the curvature. Here \(\kappa\) is the invariant pairing.
The scalar factor of each uniform one-loop pole is
\[
 \frac{g^2 C_{\rm adj}}{(4\pi)^2}
 \left(1/\epsilon-\gamma_E+\log 4\pi\right),\qquad d=4-2\epsilon.
\]
The contracted source is classically BV-closed pointwise.
This audit tests the finite effect of deliberately *mismatching*
the pole factors; it does not add a finite source counterterm
to the prescribed representative.

## Independently anchored source pole and bulk bracket

Remove the above scalar pole factor. The incoming source
counterterm coefficient, denoted \(R\), is
\[
 R=4bb-\frac18\kappa(\widehat f,f_{++}^{(2)}).
\]
It is recovered without using its Ward variation: the direct
bare pole ratios to the quadratic, cubic and quartic tree
source slots are respectively \(-4,-3,-2\).
In particular the independent
[quartic-vector replay](bmhv-bb-quartic-source-pole.md) and
[antifield-pole replay](bmhv-bb-antifield-incoming-poles.md)
test the nonlinear curvature and antifield slots.
The remaining ordinary gauge and rigid-ghost effect of \(R\)
is obtained by applying the standard pointwise BV variation
\(s_0 V_{+\dot a}=g[c,V_{+\dot a}]-\partial_{+\dot a}c-2t\bar\lambda_{\dot a}\).
The homogeneous gauge action cancels from the pairing. Thus
\[
 s_0R = \frac g8\kappa\!\left(\widehat f,\,
 [\partial_{+\dot1}c,V_{+\dot2}]
 +[V_{+\dot1},\partial_{+\dot2}c]
 +2t[\bar\lambda_{\dot1},V_{+\dot2}]
 +2t[V_{+\dot1},\bar\lambda_{\dot2}]
 \right).
\]
All expressions are local jets, with no total-derivative
quotient, equations of motion or restriction of the transfer.

The pole part of the [bulk BV action](bmhv-bb-full-renormalized.md)
is induced by the sum of \(-\tfrac32 g\partial_g\)
and a canonical rescaling. On the source slots its
canonical contribution counts each vector and each minus
gaugino antifield with weight \(+\tfrac12\).
Applying the two operations to \(bb\) gives \(R-3bb\):
the quadratic, cubic and quartic relative coefficients
are \(1,0,-1\), respectively. To compute the bulk
bracket with \(bb\), commute this derivation through \(s_0\);
the derivation acting on \(s_0(bb)\) is identically zero.
The result is \(-s_0(R-3bb)=-s_0R\). In particular this
check constructs the two brackets from the bulk rescalings
and the independently tested source pole, not from a fit
to the expected \(s_1(bb)\).

For a scratch replay, multiply the bulk factor by
\(1+\alpha_{\rm bulk}(d-4)\) and the source factor by
\(1+\alpha_{\rm source}(d-4)\). The difference in the finite
local output is
\[
 -2(\alpha_{\rm source}-\alpha_{\rm bulk})
 \frac{g^2 C_{\rm adj}}{(4\pi)^2}\,s_0R.
\]
For equal multipliers it vanishes identically. For a source-only
mismatch the first term occurs at \(g^3\), and the last at
\(g^4\). At \(g^3\) both the ordinary-ghost and rigid parts
contain terms with a minus gaugino antifield; at \(g^4\)
the nonlinear part of \(\widehat f\) supplies the extra
coupling and has no antifield.

One independent four-dimensional Cartesian sign check uses
\(V_1(p_1),\bar\lambda_{\dot2}(p_2),V_0(p_3)\) of colors
\(E_{01},E_{10},E_{00}\), respectively, where \(E_{ij}\)
is the matrix unit and \(\kappa=-\operatorname{tr}\).
\(E_{00}\) can be made traceless without affecting this
commutator. The relevant spin components are
\((V_1)_{+\dot2}=V_1,\ (V_0)_{+\dot1}=-i V_0\) and the
linear curvature of the first vector is
\((p_{1,0}+i p_{1,3})V_1\). The matrix commutator gives
\(-i\) times that curvature in the pairing. Therefore
the component of \(s_0R\) is
\(-tg(i p_{1,0}-p_{1,3})/4\) and the source-only shift is
\[
 \frac{\alpha_{\rm source}t g^3 C_{\rm adj}}{2(4\pi)^2}
      (i p_{1,0}-p_{1,3}).
\]
The [exact local replay](replay-bmhv-bb-source-pole-mismatch.mjs)
checks 120 Gaussian-integer source-variation monomials
in an \(SU(2)\) adjoint basis and the independent matrix component.

## Which evanescent terms this rules out

The uniform projected pole polynomials are four-dimensional
and \(\epsilon\)-independent. In \(\{S_d,R\}_d\) the source
restricts the bracket to the barred vector and the
projected minus antifield. The evanescent part
of the latter variation is the hatted gaugino
equation-of-motion vertex proportional to
\((\widehat{\slashed\nabla}\lambda)_-\); it is zero on
physical jets at fixed \(\epsilon\), not a
\((d-4)\) multiple of a physical operator. The bulk pole
bracket with the source uses only the same physical slots.

This distinction also holds after attaching ordinary
tree branches. With all momentum entering through physical
external legs and the physical source, it remains barred
on every edge of a tree. At a vertex with just one leg
still unchecked, the following tests hold for this action:

- A vector index into the hat space needs another hat
  vector, a hat derivative, or a spinor bilinear
  with one hat gamma. The first two are absent on the
  checked legs; the last is zero between two physical
  exterior spinors by charge conjugation in the hat factor.
- A free spinor index is proportional to the physical
  constant hat spinor if the remaining spinor or rigid
  ghost is physical and all vector indices are barred.
  The barred-momentum Majorana propagator and its
  canonical antifield pairing preserve that same
  physical spinor and its dual.
- Ghost, auxiliary and scalar multiplier slots carry
  no hat index. The ordinary gauge-fixing momentum
  factors and the rigid antighost–gaugino mixing
  satisfy the same tests.

Pruning the tree from its exterior to the insertion
then leaves no hat component that can activate a
literal hatted pole vertex. This argument is about
trees with the specified external polarizations; it
does not set loop momenta to four dimensions.
Neither an explicit \((d-4)\) factor on a physical
polynomial (the mismatch above) nor a primitive
loop with an internal hat contraction is covered
by the pruning argument. The uniform projected
pole pair therefore gives no finite remainder of
either of the two prescribed tree types. This
does not compute additional finite source partners
or prove the full one-loop differential.
