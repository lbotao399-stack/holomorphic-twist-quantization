# Physical heat-kernel bb at order g³: the quartic-source bubble

This entry computes one ordinary and two marked contractions for each choice
of bulk external attachment. These graphs have two vertices: the degree-four
part of the ordinary covariant source and the full pure-SYM cubic BV vertex
from the physical, unsplit standard gauge. No effective or twisted vertex is
substituted. The source is in the historical plus-trace normalization used in
the [g² transport](heat-bmhv-bb-g2-transport.md). Its quartic part is

$$
-\frac{g^2}{4}\operatorname{tr}
  ([V_{+\dot 1},V_{+\dot 2}][V_{+\dot 1},V_{+\dot 2}]).
$$

This is the square of the nonlinear curvature term
$(ig/2)[V_{+\dot 1},V_{+\dot 2}]$; the factor of two appears only in
the cubic source completion, not in this quartic part. For each external
slot at the bulk vertex, the other two attach directly to the source. For
external bulk momentum $p$, route the loop as $q,q-p$. Spectator
momenta do not occur in this derivative-free source and are not required
to sum to $-p$; insertion momentum need not vanish. The ordinary graph
carries the factor $-1/2$ (one exponential interaction and parallel-edge
automorphism). Each marked graph carries $+1/2$ in the same sign
convention as the g² bubble.

The exact replay retains every external field in the engine's BV alphabet,
sums the two loop colors over the full matrix-unit basis in each
contraction, and records the ordered exterior matrix units
$E_{01},E_{10},E_{00}$. The file uses $b_\mu$ to encode $p_\mu$,
not a source letter; each entry labels which exterior slot carries it.

For each ordinary polynomial numerator of degree at most one in momenta,
complete the square with times $t_1,t_2$ and $x=t_2/(t_1+t_2)$.
The loop mean is $xp$; the radial logarithm comes with the flat
$dx$ measure on $[0,1]$. The independent replay thus computes the
logarithm by $q\mapsto p/2$ in each integrated coefficient. There is
no ordinary power pole from an affine numerator. The two marked
numerators are tested separately before proper-time integration. The result
has 40 ordinary logarithm coefficients for each attachment, no ordinary
power term, and all six marked numerators identically zero. In fact the
loop momentum cancels already in each of the three ordinary color-summed
numerators. For example, in units $1/(16\pi^2)$, the attachment with
$V_1$ at the bulk slot $p_1$ and $V_0$ at $p_2$, $V_1$ at $p_3$ on the
quartic source has logarithm coefficient
$-\tfrac92 g^3(i p_0-p_3)$, with the components $p_0,p_3$ of the
momentum $p$ flowing into the bulk vertex.

The coefficients here feed the **input source renormalization**, not
a renormalized one-loop supercharge by themselves. The remaining
source-containing one-particle-irreducible cycle families at order g³ are:
the cubic source with two cubic bulk vertices or one quartic bulk
vertex, and the quadratic source with three cubic bulk vertices or one
cubic and one quartic bulk vertex. Bulk action/bridge and source
counterterm Ward contributions still have to be assembled. In particular
zero marked numerators for this bubble do not eliminate its ordinary
logarithm, prove a vanishing order-g³ row, or constitute a BMHV match.

The ordinary data are UV logarithm coefficients, not full finite
momentum-space amplitudes. In particular the finite source map to the
minimal BMHV prescription is not part of this entry.
