# Primitive outgoing charged pairs on the relative-derivative Cartan probe

This verifies the classical outgoing insertion, not the minimal-scheme
differential. Use the [bare probe](README-open-derivative.md) conventions:
the relative source is
$-\tfrac14((\nabla_{+\dot1}\widehat f)_A\widehat f_B-\widehat f_A(\nabla_{+\dot1}\widehat f)_B)$;
$C_{123}=1$, $A=1$, $B=2$, and the three exterior fields have color 3.
The exterior $\bar\lambda_{\dot1}$ has zero momentum. Both exterior vectors
are $V_{+\dot1}$, with momentum components $a=(p_1)_{+\dot2}$ and
$b=(p_2)_{+\dot2}$. This probes one component, not the general open tensor.

## Two internal source ends

Write $f=f_{++}$ and $\ell=\bar\lambda_{\dot1}$. With the factor $tg/2$
of the [finite-matching note](finite-output-matching.md) suppressed, the
rigid outgoing insertion is $f_3(\ell\cdot f)-\ell_3(f\cdot f)$.
Let $f=F e_3+u$ and $\ell=L e_3+\chi$, where $e_3$ is the unit Cartan
color vector and the perpendicular components are colors 1 and 2.
Direct expansion gives
$$(F+u_3)\chi_\perp\cdot u_\perp-(L+\chi_3)u_\perp\cdot u_\perp.$$
The constant and first variations vanish, so no second variation of a
single curvature contributes. The two quadratic pairs are
$F\chi_\perp\cdot u_\perp$ and $-L u_\perp\cdot u_\perp$, with the
**covariant** first variation of the curvature used for $u$.

With the overall ordinary BRST sign suppressed, the gauge source is
the third color component of $c\times[(\nabla_{+\dot1}f)\times f]$.
The exterior differentiated curvature is zero, so the sole quadratic pair
is $-F c_\perp\cdot(\delta(\nabla_{+\dot1}f))_\perp$. Both connection terms
are retained through
$\delta(\nabla_{+\dot1}f)=\nabla_{+\dot1}\delta f+g[\delta V_{+\dot1},f]$.
The amplitudes below include the ordinary BRST sign and one rigid
ghost–gaugino mixing for this pair.

## Matched primitive residues

These are logarithmic Taylor residues **before multiplication by
$1/\epsilon$**, in the pinned engine convention and in units of
$g^3/(4\pi)^2$, with the rigid ghost and exterior fields suppressed.

| Exterior field at the source | Hat-independent tag | Coefficient of $d-4$ |
| --- | ---: | ---: |
| Rigid, curvature spectator | $-3ab$ | $-2ab/3$ |
| Rigid, gluino spectator | $-2ab$ | $(a^2+b^2)/12+ab/4$ |
| Gauge, curvature spectator, one rigid mixing | $5ab/2$ | $7ab/12$ |
| Sum of these primitive cycles | $-5ab/2$ | $(a^2+b^2)/12+ab/6$ |

The reduced and unreduced sources agree separately by cyclic sequence,
momentum monomial, and hat tag. They share the propagators, momentum
routing, and Wick engine; this checks the source-slot, relative color,
and Wick multiplicity bookkeeping, not an independent integration engine.

For interpreting the second tag, introduce a common auxiliary mass $M>0$
in the Taylor integrals used to extract the UV logarithm. A rank $2r$
tensor monomial with denominator $(k^2+M^2)^{r+2}$ gives, per metric pairing,
$$\frac{\mu^{2\epsilon}(M^2)^{-\epsilon}}{(4\pi)^{d/2}}
  \frac{\Gamma(\epsilon)}{2^r\Gamma(r+2)}.$$
Indeed a Schwinger parameter $t$ gives the Gaussian moment
$1/(2^rt^r)$ times the metric pairings and leaves
$t^{\epsilon-1}e^{-tM^2}$ after Gaussian integration. In spherical
coordinates the angle and radius Pochhammer symbols cancel before
the expansion in $\epsilon$. Differentiating only the angular
denominator would introduce a spurious term. The explicit
$d-4=-2\epsilon$ tag therefore contributes $-(a^2+b^2)/6-ab/3$ to the local
evanescent-times-pole part of these primitive cycles, before the
Ward difference. This argument does not compute the finite massless
amplitude at exceptional momenta.

Bridges, source partners, and the Ward-completed outgoing subtraction
are not included. This primitive evanescent part cannot be subtracted
on its own from the bare relative coefficient $+8$.

Run **OPENBLAS_NUM_THREADS=1 python replay_outgoing_charged.py** with
the Stage 36 derivative replay files described in the bare-probe note.
The JSON output retains individual sequences, including zero sequences.

## Independent Ward check and Taylor denominator correction

At rigid degree zero couple the classical rigid tensor, with the rigid
ghost removed, to an ordinary dual adjoint spurion with arbitrary profile.
On the neutral Cartan jet its adjoint tensor vanishes and its neutral
component has zero first variation. Thus the source-antifield contact
and the source–bulk-pole bracket vanish on this jet. The ordinary
Slavnov test with an affine Cartan ghost then says that a constant
shift of the Cartan vector cannot change the completed pole. It
follows that the pole at $a=0$ or $b=0$ must vanish with the
corresponding zero-momentum **vector slot retained**. The other vector
packet carries nonzero operator transfer. This is a test of a local
Taylor polynomial, not a loop evaluation at exceptional momenta.

That test exposed an error in the previous specialized propagator
Taylor tag. For a null momentum shift $P$, the actual expansion is
$$\frac{1}{(k+P)^2}
 =\frac{1}{k^2}-\frac{2k\cdot P}{(k^2)^2}
 +\frac{(2k\cdot P)^2}{(k^2)^3}+\cdots.$$
Previously each increment added a numerator but did not raise the
denominator exponent. The logarithmic extraction thus misclassified
terms. The generic Stage 25 propagator already used the correct
denominator power. The specialized expansion now agrees term by term
with both that generic implementation restricted to the probe and the
geometric series, through degree three for five routings.

On the rigid gluino-spectator row the coefficient of either pure square
is $5/3$ from one cubic gauge vertex, $1/3$ from one quartic gauge
vertex, and $-2$ from two cubic gauge vertices. The sum is zero as
required. The rigid curvature-spectator and gauge/mixing rows only have
mixed momentum support. These checks do not require an extra diagram
or a finite counterterm to cancel the old pure-square **pole**.

The prior primitive outgoing table is superseded by the corrected
table above. The two connection rows of the bare derivative probe
are unchanged under this correction; see the separate bare-probe
replay for its full result.
