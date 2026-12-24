# Ordinary source–bulk pole identity in the open-color three-field channel

Use the physical-projected Majorana BMHV action and the first
relative holomorphic derivative insertion
\[
 {\cal O}_{AB}=-\tfrac14\left((\nabla_{+\dot1}\widehat f)_A\widehat f_B
                   -\widehat f_A(\nabla_{+\dot1}\widehat f)_B\right).
\]
At rigid degree one and coupling \(g^3\), with one physical gluino
and two physical vectors outside, the independently integrated
ordinary \(1/\epsilon\) source residues and the tree bulk-pole
bracket cancel identically for \(SU(N)\). The color indices remain
open; the identity holds before kinematic specialization, with
arbitrary insertion transfer. It does not concern the explicit
\(d-4\) or barred finite terms, exterior antifields or ghosts,
different exterior multiplicities, or a full one-loop \(s_1\).

## Assembly of the BV variation

The [ordinary incoming three-vector tensors](open-derivative-incoming-vector-full-pole.md)
are varied by \(s_0 V_{+\dot a}=-2t\bar\lambda_{\dot a}\).
There are two incoming antifield contributions. The
[three-exterior residue](open-derivative-incoming-antifield-pole.md)
uses the linear Euler variation of the exterior minus antifield.
The [two-exterior residue](open-derivative-incoming-antifield-quadratic.md)
uses the nonlinear Euler variation; in the graph with vector
\(i\) attached to that variation the antifield momentum is
\(q+p_i\), with \(q\) the gluino momentum. This attaches to
both vector legs with their independently retained labels.

For each \(i=1,2\), let \(p_i,V^{(i)}\) be the independent
vector momentum and polarization. Write
\[
 F_i=(p_i)_{+\dot2}V^{(i)}_{+\dot1}-(p_i)_{+\dot1}V^{(i)}_{+\dot2},\qquad
 E_i=V^{(i)}_{+\dot2}\bar\lambda_{\dot1}
     -V^{(i)}_{+\dot1}\bar\lambda_{\dot2}.
\]
In the engine conventions the linear antifield variation is
\(q_{+\dot2}\bar\lambda_{\dot1}-q_{+\dot1}\bar\lambda_{\dot2}\).
The nonlinear one replaces the antifield by \(-ig E_i\)
times \(C_{LDC}\), where \(L\) is the contracted antifield
color, \(D\) the attached vector color and \(C\) the gluino
color. The two terms in the Majorana Euler derivative have
equal sign after the Grassmann and color exchanges; this
sign is tested directly in the [SU(3) replay](open-derivative-su3-single-longitudinal.md).
The source-sector sum subtracts both the
[outgoing rigid and shifted gauge graphs](open-derivative-outgoing-gauge-pole.md),
without dropping any slots or setting any momenta to zero.

## Independent bulk pole bracket

Let the bulk canonical/coupling derivation be the one in the
[pinned pole subtraction](../bmhv-bb-full-renormalized.md):
the coupling part is \(-\tfrac32g\partial_g\), and the
canonical vector, minus antifield and barred gluino weights
are \(+1/2,+1/2,-1/2\), respectively.
This derivation weighs the quadratic source by 1 and the
cubic source by 0. On the \(tg^1\) three-field outgoing tree,
its weight is \(-3/2+1/2+1/2-1/2=-1\).
On this physical projection the mixed auxiliary-antifield
generator does not contribute, and the ordinary-ghost terms
stay in exterior ghost slots. Commuting the derivation and
\(s_0\) and reversing the counterterm sign gives two terms in
the bare bulk bracket, with common \(g^2 C_{\rm adj}/[(4\pi)^2\epsilon]\):

1. The nonlinear Euler variation of the quadratic antifield
   source, whose derivative tree before the variation has
   coefficient \(i((q+p_i)_{+\dot1}-(p_{3-i})_{+\dot1})/2\)
   multiplying the antifield and the spectator curvature
   \(F_{3-i}\), with antisymmetrization of \(A,B\).
2. The rigid connection variation of the original covariant
   source. Indeed \(s_0\widehat f\) is a gauge rotation, while
   variation of the connection in \(\nabla_{+\dot1}\)
   inserts \(-2tg[\bar\lambda_{\dot1},\,\cdot\,]\). The two
   linear curvature letters in engine units are \(F_1/2,F_2/2\).
   Their product thus gives \(-tg\,\bar\lambda_{\dot1} F_1F_2/2\)
   multiplying the corresponding signed commutator color tensor.

Neither bulk term was fitted to an amputated residue. The
first alone accounts for the bulk pole on the previous rank-two
single-longitudinal witness, on which the second vanishes.

## Exact cancellation

The [exact checker](check-open-derivative-ordinary-ward-full.py)
assembles the complete five-index polynomial and reduces it to
fundamental trace words using matrix completeness and commutators.
The only four residual words contain one-letter traces, which vanish
for traceless \(SU(N)\) generators. The use of full matrix-unit
completeness on internal lines is valid: the identity component of
a structure constant is zero; a metric linking two exterior indices
is evaluated by the same trace form. An independent direct adjoint
contraction can additionally test all \(3^5=243\) \(SU(2)\) tuples
using `--su2`. The initial loop residues were separately computed
with Taylor and parameter-first integration before any of this
Ward assembly. The color reduction is not used to determine the
loop numerators or signs.
