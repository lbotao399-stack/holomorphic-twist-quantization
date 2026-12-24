# Nonexceptional projection for the finite mixed-momentum coefficient

This is a prescription for a finite calculation, not its result.
Use the exterior colors and spin polarizations of the
[bare probe](README-open-derivative.md). Let $p$ be its nonzero
complex barred null momentum direction. Choose real Euclidean
orthonormal $n,m$ perpendicular to both $\operatorname{Re}p$
and $\operatorname{Im}p$, with the bilinear Euclidean metric
extended to complex momenta. They exist because $p^2=0$ means
the real and imaginary parts are orthogonal with equal nonzero norm.

For a common positive scale $\rho$ and a pair of real shape parameters
$(u,v)$, use exterior momenta
$$p_1=ap+\rho n,\qquad p_2=bp+\rho m,\qquad
q=\rho(un+vm),$$
with the insertion carrying the negative sum. No ordinary Ward or
elementary-equation term is to be set to zero using the original
Cartan jet in this off-shell calculation.

For the following shapes, the nonempty subset squares divided by
$\rho^2$ are as listed, in the order $p_1,p_2,q,p_1+p_2,p_1+q,p_2+q,p_1+p_2+q$.

| $(u,v)$ | Nonempty subset squares |
| --- | --- |
| $(2,3)$ | $1,1,13,2,18,20,25$ |
| $(1,4)$ | $1,1,17,2,20,26,29$ |
| $(3,1)$ | $1,1,10,2,17,13,20$ |

All of these are independent of $a$ and $b$. The entries are also
positive, and the continuations stay inside the same analyticity
region of the scalar integrals. The full complex Gram matrix can
still be singular; do not use inverse Gram reduction.

## Direct shifted tensor integral

For a chosen ring let $Q_i$ be its propagator shifts, let $\nu_i$ be
the powers of its scalar propagators, and let $N=\sum_i\nu_i$. Combine
them with simplex parameters $x_i$, shift the loop momentum by
$\sum_i x_i Q_i$, and set
$$\Delta=\sum_{i<j}x_i x_j (Q_i-Q_j)^2.$$
A nonzero difference is a signed subset of the exterior momenta in
a cyclic routing, so $\Delta$ is independent of $a,b$ for every
ordering. Coincident shifts, for example from a zero-transfer mixing
vertex, must retain their multiplicity and the original numerator.
Positivity in the simplex interior does not by itself settle endpoint
convergence for coincident shifts.

At this stage take the coefficient of $ab$ in the shifted **numerator
only**. For any monomial of even loop rank $2r$, the scalar integral
multiplying each metric pairing is
$$\frac{\mu^{2\epsilon}}{(4\pi)^{d/2}}
  \frac{\Gamma(N-r-d/2)}{2^r\Gamma(N)}
  \Delta^{d/2+r-N}.$$
To derive it, use a Schwinger parameter for the $N$-th power,
apply the Gaussian pairing $1/(2^rt^r)$, and integrate the remaining
power $t^{N-r-d/2-1}$ against $\exp(-t\Delta)$. The
$\Gamma(N)$ here cancels the ordinary simplex prefactor
$\Gamma(N)/\prod_i\Gamma(\nu_i)$. Keep barred and hatted metric
pairings separate, and set $d=4-2\epsilon$ only after contracting the
numerator. Odd-rank loop moments vanish. All exterior shifts are barred.

For a completed local homogeneous degree-two difference, the extracted
mixed coefficient is the original null-probe mixed coefficient:
the two derivatives select one copy of $p$ from each vector momentum,
and no transverse momentum can survive in that coefficient. No
$\rho\to0$ limit of individual finite diagrams is necessary.

## Distinguish scale and shape checks

Repeat the assembled difference at a genuinely different $(u,v)$
and at a different $\rho$. Even perfect invariance under $\rho$ alone
does not test locality: it misses functions of invariant ratios.
For example, a logarithm of $(p_1+q)^2/(p_2+q)^2$ is scale invariant
but changes from $\log(18/20)$ to $\log(20/26)$ between the first
two shapes. For this single-scale family, the homogeneous one-loop
bare mixed coefficient carries $\rho^{-2\epsilon}$; hence the
coefficient of its common scale logarithm follows from the total UV
pole (when there is no separate IR pole). The shape checks test
additional nonlocal dependence. Neither a pair of numerical shape
checks nor the previous null-probe pole table is a proof of locality.

The calculation still needs the complete incoming, outgoing, ghost,
antifield, and counterterm insertions in the same prescribed scheme.
