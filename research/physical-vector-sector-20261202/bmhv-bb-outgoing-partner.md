# Direct cancellation of the classical outgoing partner of contracted bb

This calculation fixes the homogeneous, projected
\(\overline{\rm MS}\) physical BMHV convention of the
[recorded contracted source](bmhv-bb-full-renormalized.md).
We compare the two bare **unmarked outgoing** insertions
before loop integration, then integrate them separately
as a regression. This does not set the hatted variation
of the incoming operator to zero.

## Two independent vertices

In the Stage 25 \(e^{S/\hbar}\) convention, use the
equivalent curvature normalization
\[
  \frac i2 f_{++}+\lambda_-^\ddagger
\]
on the fixed rigid ray. Here the antifield and curvature
are in the Stage 25 normalization; the literal \(b\) is
\(-\widehat f/4\) in the article normalization.
The curvature part has the linear vertex
\((i/2)(\partial_{+\dot1}V_{+\dot2}
-\partial_{+\dot2}V_{+\dot1})\) and the commutator part
\((ig/2)[V_{+\dot1},V_{+\dot2}]\).
Compute its rigid variation by replacing the vector
in each slot by \(i\xi_0^T C_4\bar\gamma_\mu\lambda\).
Compute the antifield variation separately by taking
the minus Euler row of the Majorana kinetic action
and its ordinary connection. Its two barred tensors
are
\[
 i p_\mu(C_4\bar\gamma^\mu)_{-j},
 \qquad g(C_4\bar\gamma^\mu)_{-j}.
\]
There is no extra Majorana \(1/2\) in an Euler
derivative of the quadratic Grassmann action.
Normalize the color order of the second vertex as
\(F_{ABC}V_\mu^B\lambda_j^C\). Replacing the first
vector in the commutator requires an odd color-slot
exchange relative to replacing the second.
The two tensors obtained from the curvature are
exactly the negatives of the tensors from the
Euler derivative, for every Cartesian spin, vector
and momentum component.

Multiplying each varied factor by the same unvaried
completed factor gives 12 opposing source tensors
on the two sides, including a spectator minus antifield.
Their slot ordering, momenta, color tensors and barred
spinor projections coincide. Neither tensor contains a
regulator-dependent scalar normalization or a hidden
hat sum. Thus their sign relation is an identity before
contracting with **any** \(d\)-dimensional propagator.
It cancels power counting, poles, finite rational terms
and nonlocal finite terms in the common outgoing lift.
The canonical gauge variations give only a covariant
rotation of the completed letter and hence cancel in
its invariant square. In four dimensions this leaves
the literal pointwise identity \(s_0(bb)=0\), without
using the field equations on any external leg.

For a numerical regression the replay integrates each
side independently at \(g^2\), with ordinary
gaugino–vector or Yang–Mills cubic vertices and both
cut placements. Taylor and shifted-simplex routes
give the same 1,304 nonzero spin/color/jet entries
from each side: 472 ordinary UV residues and 832
coefficients of \(d-4\) in UV residues, the latter
giving finite terms upon integration. Each entry on
the other side has the opposite sign, before summation.
The included exterior packets are a vector and a
gaugino, and a gaugino with a spectator minus antifield.
The exact vertex identity is what extends the
cancellation to all orders in \(g\) and to finite
nonlocal terms, not the \(g^2\) residue check alone.

## What this disposes of in the fixed subtraction

The unmarked classical physical outgoing operator is
the zero jet. Its **common linear** lift and its
subtraction are zero; separately subtracting the two
nonzero parts with different finite conventions would
not implement that prescription. In particular the
test does not remove the internal hatted Euler vertex:
the full \(d\)-dimensional action bracket also has
\((C_d\hat\gamma^m\widehat\nabla_m\lambda)_-\), which
survives as the operator cut already integrated in the
marked calculations. An explicit \(d-4\) multiplier on
one barred partner would similarly be a different
evanescent prescription. The independently reconstructed
[uniform incoming and bulk pole brackets](bmhv-bb-source-pole-mismatch.md)
cancel as their common projected Laurent coefficient,
so there is no finite remainder from changing just one
scalar multiplier in the prescribed scheme.
The finite source input is set to zero in this
representative; [finite input](bmhv-bb-finite-input-invariants.md)
or independent changes to the output normalization
are different comparisons.

For the step that moves the cycle away from the marked
insertion, there is a useful additional check.
The momentum on a joining tree edge is barred since
it is a sum of external barred momenta. Any
evanescent mark in this calculation is zero even if
one leg is not known to be physically polarized:
the hatted Euler derivative part contains a hat
momentum and the nonlinear part needs both a hat
vector and a nonphysical gaugino. With only the
vector off the physical subspace its remaining hat
gamma is between two equal physical hat spinors
and has zero matrix element. The hatted pieces of
the cubic gaugino defect and the auxiliary-antifield
defect each contain two such one-gamma bilinears;
one has both ends physical if at most one leg is
off the physical subspace. For the gaugino-antifield
defect the projected hatted remainder is again a
hatted Euler vertex. The strictly barred defect
pieces are zero on the physical subspace and their
hat matrix elements on an unchecked spinor depend
only on its pairing with the physical spinor.
In a one-loop graph whose evanescent mark is
off the cycle, only one tree branch of that vertex
can approach the cycle. All other branches can be
pruned to the physical subspace. The resulting
one-unchecked-leg condition kills the mark before a
remote ordinary loop can generate a pole-times-evanescent
term there. This argument does not cancel a marked
integrated bulk **cycle** sewn to the source; that
requires the separately verified bulk restoring
amplitudes.

This distinguishes a zero classical outgoing partner
in the uniform physical prescription from both the
nonzero primitive \(s_1\) amplitude and a new finite
scheme comparison.

[Replay](replay-bmhv-bb-outgoing-partner.py) and
[receipt](bmhv-bb-outgoing-partner-receipt.json).
