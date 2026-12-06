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
