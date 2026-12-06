# Contracted bb: finite ordinary plus-antifield triangles

This is an audit of the *ordinary incoming 1PI composite insertion*,
not a correction to the extracted local differential. Use the pinned
Stage 25 Euclidean action weight and the physical projected BMHV
external states, with $d=4-2\epsilon$. The insertion studied here
has a curvature-curvature component
$\sum_A((i/2)f_{++,A})^2$, the field component of the engine's
completed curvature square. For the literal $bb$, multiply this
part by $-1/4$. No derivative is added to either input.
The rigid bulk antifield vertices are the quadratic-vector
terms of $\lambda^{\ddagger +}s_0\lambda_+$ and
$\lambda^{\ddagger -}s_0\lambda_-$. The bulk gauge antifield
vertex $\lambda^\ddagger[c,\lambda]$ is tested separately with
the shifted ghost–gaugino mixing.

## Local terms

For one exterior plus antifield, the full off-shell polynomial
of the ordinary pole and the explicit-hat finite residue is
zero, separately for each nonzero candidate attachment, both
at $g^2$ with one vector and at $g^3$ with two vectors. The
tests keep every physical component of the exterior vectors and
transfer momenta. The analogous local residues for plus–minus
and plus–plus exterior antifields at $g^2$ are also zero.
The gauge antifield sectors enumerated here have no compatible
primitive ring. The ordinary curvature source has vector
internal lines, while without exterior ghosts or gluinos a
gauge or ghost vertex with two fermionic slots cannot convert
one of these lines into a ghost or gluino inside a primitive
cycle. This argument does not exclude reducible diagrams.

The replay validates each surviving color graph as a connected
one-cycle tensor network with one incidence per exterior color
and two per internal color. The branch tensors can therefore
be collapsed to nested commutators at the cycle. With two or
three exterior colors there is respectively at most one
universal adjoint trace tensor, with a nonzero component in
$SU(2)$. Thus those component tests are faithful on the
local color space rather than checking an arbitrary sample of
group factors.

## Ordinary finite parts are not zero

At $g^2$ it is not legitimate to discard all plus-antifield
ordinary graphs on the basis of those local zeroes. After
combining loop orientations and choosing a common routing, the
following two ordinary all-vector triangle families retain
nonzero numerators:

* The two linear curvatures at the source, the cubic
  Yang–Mills vertex supplying the exterior vector, and the
  quadratic-vector plus-antifield vertex supplying
  $\lambda^{\ddagger +}$.
* The two linear curvatures at the source and a quadratic-vector
  rigid vertex at each remaining corner, supplying
  $\lambda^{\ddagger +}$ and $\lambda^{\ddagger -}$.

For example take Euclidean momenta $p=(1,0,2,0)$ for
$\lambda^{\ddagger +}$ and $q=(0,1,0,2)$ for the other
exterior leg, and vector polarization $(1,0,0,1)$ in the
first family. Both exterior colors are the first generator of
the real $SU(2)$ structure-constant basis
$C_{abc}=\varepsilon_{abc}$. The transfer is $-p-q$.
Strip $g^2/(4\pi)^2$ and the rigid factors $t$ and $t^2$,
respectively. With $I_3$ the massless scalar triangle with
the three squared separations $5,5,10$ in the same convention,
the two finite answers are, respectively,
\[
 \frac{9+3i}{5}\log 2+\frac{-3+3i}{2}I_3-\frac{3+3i}{20},
 \qquad \frac{12i}{5}\log 2.
\]
These are **incoming** amplitudes with an exterior antifield,
not its Euler image and not (s_1$bb$).
The analytic scalar-master result was compared against a direct
ordered-simplex Duffy integration in four independent
nonexceptional samples, with no Ward identity used to infer
either family. The finite pole-free graphs can matter in a
complete unmarked Ward replay; whether and how their nonlocal
terms cancel must be checked with the ordinary partners and
bulk sewing. The present check does not change a locally
extracted coefficient or assert that the complete Ward sum is
nonzero. Four-distinct-route ordinary $g^3$ box integrals
are not evaluated here; the exact symbolic numerator replay identifies
three four-distinct-route groups and three three-distinct-route groups.

### Equal-scale check

Take instead $p=(1,1,0,0)$ and $q=(-1,0,1,0)$ with the same colors
and vector polarization. Now $p^2=q^2=(p+q)^2=2$ and the two-momentum
Gram determinant is 3. This leaves independent scalar-triangle and
rational coefficients but eliminates the bubble logarithms: the
bubbles share one scale and the total pole is zero. For the same
two families in the same order the finite parts are
\[
 \frac{4i}{3}I_3(2,2,2)+\frac{1}{6}-\frac{i}{3},
 \qquad -\frac{4(1+i)}{3}I_3(2,2,2).
\]
The finite rational in the first result comes from the
$d-2$ transverse angular factor multiplying the reduced bubble
poles. The second amplitude is a pure scalar-triangle contribution
at this off-shell point. Neither statement is a claim about the
complete Ward variation.

## Replay

From this directory, with the same sibling Stage 25/35 engines
and local derivative replay dependencies as the existing
research notes:
```sh
python audit-bb-plus-and-gauge-antifields.py out/bb-additional-af-g2.json --order 2
python audit-bb-plus-and-gauge-antifields.py out/bb-additional-af-g3.json --order 3
python audit-bb-plus-barred-integrands.py out/bb-additional-af-barred-g2.json --order 2
python reduce-bb-plus-antifield-g2.py
```
The scripts are placed beside the derivative replay dependencies
in `open-holomorphic-derivative-g3/`. The local checks use all
Cartesian momentum and polarization coefficients. The scalar
replay compares analytic beta-moment reduction to Duffy
quadrature without pole fitting.
