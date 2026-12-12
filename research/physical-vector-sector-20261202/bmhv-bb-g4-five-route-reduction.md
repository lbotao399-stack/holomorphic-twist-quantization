# Five distinct ordinary routes at one loop

At order $g^4$, contracted $bb$ source graphs with four exterior
fields can contain five distinct routes. A shifted ghost–gluino
mixing can add a repeated propagator. This note checks the
finite reduction of this integral family; it is not the full
ordinary $g^4$ Ward sum.

Let the five shifts be $P_i$ and assume four independent
differences $P_i-P_0$ in the physical exterior space. The full
squared inverse propagators are $D_i=(\ell+P_i)^2$. In the
five-route block the four-dimensional part of $\ell$ is fixed
linearly by the differences of the $D_i$:
\[
 2\bar\ell\cdot(P_i-P_0)=D_i-D_0-P_i^2+P_0^2 .
\]
Since these directions span the physical Cartesian space,
the barred numerator has no transverse components in this
initial block. A zero transverse contraction must be removed
before dividing by the angular factor $d-4$. The canceled
inverse propagators, when retained as lower-topology
numerators, are still the full $d$-dimensional norms. The
lower-route tensor recursion therefore keeps their
dimension-dependent angular factors through order $\epsilon$.

For the scalar reduction let $Y_{ij}=(P_i-P_j)^2$,
$\beta=Y^{-1}\mathbf 1$ and $B=\sum_i\beta_i$.
As in the [doubled box derivation](bmhv-bb-g3-ordinary-box-cuts.md),
use $F=x^TYx/2$ and the tangent vector $\beta-Bx$.
On the simplex its contraction with $\nabla F$ is $1-2BF$.
Its face flux and ordinary divergence yield
\[
 I_5^{4-2\epsilon}
 = \sum_j\beta_j I_{4,\mathrm{omit}\,j}^{4-2\epsilon}
   +2\epsilon B I_5^{6-2\epsilon}.
\]
At nonexceptional Euclidean momenta the dimension-raised
unit-power pentagon is finite, so it drops from the
four-dimensional scalar coefficient. For a doubled
line the tangent vector uses the corresponding row of $Y^{-1}$
as its constant term and gives
\[
 I_{5,i^+}^{4-2\epsilon}
 =(2+2\epsilon)\beta_i I_5^{4-2\epsilon}
 +\sum_j(Y^{-1})_{ij} I_{4,\mathrm{omit}\,j}^{2-2\epsilon}.
\]
The latter dimensional shift has infrared poles in individual
masters. In the reduction they and their finite parts are
kept until the original ordinary amplitude has been assembled.

The Cartesian reducer is checked against independent grouped
Duffy integration for a unit scalar pentagon, a rank-three
tensor pentagon, and a six-propagator tensor pentagon with one
duplicate shifted denominator at zero. These probes have
independent route differences and finite original integrals.
The maximum numerical deviation is below $1.2\times10^{-8}$.
The old six four-route regressions pass with the same code.
This does not dispense with explicit hat contributions or
with the other source and bulk channels at $g^4$.

```sh
python bmhv-five-route-master-probe.py
```

## Rank-three five-route cross-check

The reducer now also covers a rank-three probe with exterior momenta
$(1,0,0,0)$, $(0,1,0,0)$, $(0,0,1,0)$ and $(1,2,3,0)$.
Write $D_i=(\ell+P_i)^2$ for the **full** dimensional inverse
propagators. The coefficients are obtained from the nullspace of the
matrix with columns $(1,P_i)$. For all 24 cumulative routings,
each four-route pinch has rank three and the affine coefficient vector
has a nonzero contraction with the squared shifts. In the displayed
external ordering the coefficient vector is $(1,1,1,-4,1)$ and the
contraction with $P_i^2$ is $20$. Therefore
$$
  \sum_{i=0}^4 c_i D_i=\sum_{i=0}^4 c_i P_i^2
$$
holds at the integrand level in full dimension. Dividing by the right
side replaces a five-route tensor integral by the weighted sum of
ordinary four-route pinches without changing the numerator. If one
route is doubled, the corresponding pinch first leaves an ordinary
pentagon, to which the same identity is applied again. This geometry
supplements, rather than replaces, the independent rank-four probe.

The replay certifies all affine coefficients exactly and checks the
resulting formulas with direct sector integrals in two cases: the
unit scalar pentagon and the repeated zero route with transverse
numerator $(\bar\ell_4)^2$. The observed deviations at 32 product nodes
are below $10^{-10}$ in both cases. These are reduction tests, not an
ordinary Ward graph sum.

The angular implementation now uses cached polynomial powers over
Gaussian rationals, while retaining the same epsilon expansion and
full-dimensional denominator recursion.

### Odd tensor across the rank transition

For an independent bridge between the two implementations, start
with shifts $0,e_1,e_1+e_2,e_1+e_2+e_3$ and lift the fifth shift to
$(2,3,4,\delta)$. Write $t=\delta^2$ and $H=(20+t)^2+3t$. The
five components of $Y^{-1}\mathbf 1$ are
$$
 H^{-1}(20+2t,\ 20+t,\ 20+t,\ -80-3t,\ 20+t).
$$
Their sum is $2t/H$. The replay checks the polynomial matrix
identity for arbitrary $t$, including its affine limit.

For the ordinary unit-power pentagon with numerator $\bar\ell_4$,
let its finite integral, with the common loop factor stripped, be
$A(\delta)$. The full inverse denominators obey
$$
 D_0+D_1+D_2-4D_3+D_4=20+t+2\delta\bar\ell_4 .
$$
Let $B_i$ be the physical scalar box obtained by pinching route $i$.
At fixed nonzero $\delta$, the scalar pentagon reduction then gives
the manifestly regular finite ratio
$$
 \frac{A(\delta)}{\delta}
 =\frac{-(17+t)B_0 +3B_1+3B_2-(32+t)B_3+3B_4}{2H}.
$$
No interchange of an unbounded dimensional-regulator limit and the
planar limit is required: take the finite coefficient at fixed
nonzero $\delta$ first and use this nonsingular expression.

Alternatively, differentiating the convergent integral at
$\delta=0$ gives $-2$ times the affine pentagon with its last
route doubled and numerator $\bar\ell_4^2$. The replay matches
the exact box coefficients of this doubled integral to the above
formula at $t=0$. It also compares the full rank-four tensor
reducer to the regular formula coefficient by coefficient for
$\delta=1,\frac12,\frac14,\frac18,\frac1{16}$, checks odd parity
on the reflected routes, and checks all these values with direct
sector quadratures. The limiting scaled value is about
$-7.5692378\times10^{-4}$. This test concerns tensor reduction,
not graph or Ward closure.

    OPENBLAS_NUM_THREADS=1 python check-bmhv-five-route-rank-transition.py
