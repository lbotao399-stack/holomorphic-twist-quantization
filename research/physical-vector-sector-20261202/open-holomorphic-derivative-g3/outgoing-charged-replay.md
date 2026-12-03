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
| Rigid, curvature spectator | $-7ab/2$ | $-3ab/4$ |
| Rigid, gluino spectator | $-(a^2+b^2)/2-5ab$ | $0$ |
| Gauge, curvature spectator, one rigid mixing | $5ab/2$ | $7ab/12$ |
| Sum of these primitive cycles | $-(a^2+b^2)/2-6ab$ | $-ab/6$ |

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
$d-4=-2\epsilon$ tag therefore contributes $+ab/3$ to the local
evanescent-times-pole part of these primitive cycles, before the
Ward difference. This argument does not compute the finite massless
amplitude at exceptional momenta.

Bridges, source partners, and the Ward-completed outgoing subtraction
are not included. In particular, $+1/3$ is not to be subtracted on its
own from the bare relative coefficient $+8$.

Run **OPENBLAS_NUM_THREADS=1 python replay_outgoing_charged.py** with
the Stage 36 derivative replay files described in the bare-probe note.
The JSON output retains individual sequences, including zero sequences.
