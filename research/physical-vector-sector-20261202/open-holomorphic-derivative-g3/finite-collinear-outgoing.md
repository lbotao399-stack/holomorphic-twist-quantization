# Finite primitive outgoing replay by collinear tensor bubbles

This evaluates a subset of the outgoing form factor, not the complete
Ward difference. Use the same insertion, conventions, and external colors
as in [the primitive pole replay](outgoing-charged-replay.md). The rigid and
ordinary-gauge source vertices are unreduced here: the special source-slot
zeros of the original null jet need not hold off shell.

## Integrand reduction

Let $p$ be the original barred null direction and $n$ a real barred unit
direction orthogonal to it. In the pinned basis choose the fourth Cartesian
axis for $n$. Set $p_1=ap+r_1n$, $p_2=bp+r_2n$, $q=r_3n$, with the insertion
carrying minus their sum. All $r_i$ are positive in this replay. Squared
subset invariants are nonzero and independent of $a,b$. In particular
the exterior gluino must carry $q\ne0$; setting it to zero gives duplicate
channels and incorrectly drops ghost–gluino mixing integrals as scaleless.

For a propagator of power $M$, a null shift changes its squared denominator
by $2(k\cdot p)(\alpha a+\beta b)$, where $\alpha,\beta$ are routing
coefficients. The degree-two geometric coefficient contributes
$4M(M+1)\alpha\beta(k\cdot p)^2/D^{M+2}$ to the $ab$ coefficient,
and product-rule terms between factors are retained. At $a=b=0$ each
remaining denominator is $D_t=(k+tn)^2$. Any three distinct $t_i$ obey
$$1=\sum_{i=1}^{3}\frac{D_{t_i}}{\prod_{j\ne i}(t_i-t_j)}.$$
Each insertion of the identity reduces the total denominator power by
one and eventually gives at most two distinct shifts. These identities
use the whole $d$-dimensional $k$ and leave hatted numerator factors
unchanged.

For a bubble with two shifts $t,u$ and powers $A,B$, use the Feynman
parameter $x$ with weight $x^{B-1}(1-x)^{A-1}$. Shift by
$(t+(u-t)x)n$, expand each numerator factor, and retain the barred and
hatted metric pairings. With even rank $2r$ after the shift, an additional
$x^j$ factor yields the gamma ratio
$$
\frac{\Gamma(-v+\epsilon)\Gamma(B+j+v-\epsilon)\Gamma(A+v-\epsilon)}
{2^r\Gamma(A)\Gamma(B)\Gamma(A+B+j+2v-2\epsilon)}
\big((u-t)^2\big)^{v-\epsilon},\qquad v=2+r-A-B.
$$
The formula strips $(4\pi)^{-d/2}$ and the renormalization scale.
It follows by integrating the Gaussian with Feynman mass
$x(1-x)(u-t)^2$ and then applying the beta integral. The implementation
sums the analytically continued terms in dimensional regularization;
single-shift scaleless integrals are zero in this sum, never assigned a
separate UV pole. Individual reduced bubbles can contain endpoint poles.

## Results for the two shapes

The table is the coefficient of $ab$ in the primitive outgoing sum,
with the same exterior fields and rigid ghost suppressed as in the pole
replay and a common factor $g^3/(4\pi)^2$. Set the overall momentum scale
and the modified minimal subtraction scale to one. The explicit
evanescent column is the $d-4$ numerator factor times the pole, *not*
the net finite result.

| $(r_1,r_2,r_3)$ | Pole residue | Explicit evanescent finite | Other finite rational part | Logarithmic part |
| --- | ---: | ---: | ---: | --- |
| $(1,2,4)$ | $-5/2$ | $-1/3$ | $-4267/540$ | $-24301\log 2/4050+61\log 3/12+169\log 5/48$ |
| $(1,3,8)$ | $-5/2$ | $-1/3$ | $-3065/396$ | $-9752\log 2/3267+499\log 3/3872+3683\log 11/864$ |

The two shapes reproduce the old local pole and evanescent mixed
coefficient separately for the rigid diagrams and the ones with the
ordinary gauge variation and one rigid mixing. The nonlocal logarithms
remain in this primitive form factor. They are **not** to be subtracted
in isolation from the bare $+8$ on the original Cartan probe. The
remaining Ward and operator terms must be evaluated at the same shapes,
including source partners and bridges where required by the matching.
This gives two exact cancellation targets for that next calculation.

Run the scalar/tensor controls with **python collinear_bubble_moments.py**.
Run the graph replay from the Stage 36 derivative scripts with
**OPENBLAS_NUM_THREADS=1 python replay_outgoing_finite_collinear.py rigid 1 2 4**.
Replace **rigid** by **gauge** for the ordinary gauge-variation piece,
and **1 2 4** by **1 3 8** for the second shape. JSON records retain the
contributions of each sequence, including zero sequences.
