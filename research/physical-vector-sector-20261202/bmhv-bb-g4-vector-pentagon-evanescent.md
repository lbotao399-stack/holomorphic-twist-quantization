# Contracted bb: evanescent finite term of the ordinary four-cubic vector ring

This is the primitive **unmarked** five-propagator source graph family,
not the complete $g^4$ Ward sum. The source has two linear curvature
slots from the contracted square $\widehat f_A\widehat f^A$; this family
uses neither nonlinear source curvature nor a source antifield. There
are four ordinary cubic Yang–Mills vertices. The first external leg is
the gluino substituted into the tree rigid variation of the vector;
the other three legs are vectors. This computation retains the internal
BMHV vector components rather than replacing the loop by a four-dimensional
one. It is a separate calculation from the marked source defect.

## Cubic rule and the leading polynomial

Orient the ring from one source slot to the other. With the two oriented
internal slots and the external slot ordered as $(1,2,3)$, their leading
large-loop momenta are $(+\ell,-\ell,0)$. For each ordering of the slots,
use the cubic kinematic tensor
$-i\,\delta_{\mu_a\mu_c}p_{a,\mu_b}$ with the corresponding
antisymmetric color sign (the coupling is suppressed). The two source
ends multiply the linear curvature form factors with opposite leading
momenta. The source is barred, so the internal vector state at each
endpoint lies in the physical subspace.

A hat metric in this single ring preserves the extra-dimensional
direction. Any segment of extra-dimensional vector indices starts and ends
at mixed cubic vertices which insert $\widehat\ell$. Thus each such
segment contracts to $\widehat\ell^2$; there is no independent closed
extra-dimensional metric trace for this topology. One can form the
leading numerator with five component labels, using the fifth as the
direction of $\widehat\ell$. This is a numerator device, not a
five-dimensional replacement for the integration measure. The first
replay checks all 100 local components against the four unsummed BMHV
cubic terms.

With five denominators, only total loop degree six contributes an
evanescent finite term: the positive powers of the extra-dimensional
norm cause an explicit $\epsilon$, and subleading terms have no UV pole.
There are no infrared poles at the nonexceptional Euclidean routing.
For an even barred monomial with powers $2a_j$ and hat power
$(\widehat\ell^2)^k$, its angular factor relative to the radial
logarithmic integral is
$$
  \frac{(-\epsilon)_k\prod_{j=1}^{4}(1/2)_{a_j}}{(2-\epsilon)_3},
  \qquad k+\textstyle\sum_j a_j=3 .
$$
Here $(x)_a=x(x+1)\cdots(x+a-1)$, and the radial logarithmic pole is
$1/\epsilon$ in the normalization that removes $(4\pi)^{-2}$.
For $k>0$ the finite coefficient is consequently
$- (k-1)!\prod_j(1/2)_{a_j}/24$. Odd barred powers vanish.
This is a direct angular computation; no Ward identity or twisted
coefficient enters.

## Result and checks

For **this family**, the evanescent finite term is $-1/4$ times the
barred pole residue for every set of physical vector polarizations,
before inserting the rigid replacement in the first slot. The exact
replay checks the equality for all $4^4$ polarization-basis components
of the oriented cubic chain. Multilinearity extends the result, and
external permutation and the color contraction preserve it. This
identity does not constrain the ordinary barred finite part or any
other graph family.

For the dotted gluino component 1 and vector polarizations
$(1,0,0,1),(0,1,1,-1),(0,0,1,1)$, the projection is:

| Ordered external colors in the SU(2) probes | Barred pole residue | Evanescent finite |
|---|---:|---:|
| (1,1,2,2) | -11/3 | 11/12 |
| (1,2,1,2) | 11/6 | -11/24 |
| (1,2,2,1) | 11/6 | -11/24 |

These are in the existing source-engine normalization, with the common
$g^4/(4\pi)^2$ and rigid ghost stripped, before conversion to literal
$bb$. With external colors named $A,B,C,D$, the coefficient
vectors in the universal adjoint-trace order $ABCD,ABDC,ACBD$
are $(-11/6,-11/6,11/3)$ and $(11/24,11/24,-11/12)$.
The probe inversion and the trace convention are those checked in
`audit-bb-higher-ordinary-color.py`.

The second replay independently sums 2,866 full Wick attachments in
one oriented routing for colors $(1,1,2,2)$. It compares the leading
numerator at barred loop vector $(1,-2,3,5)$, separately at hat ranks
zero, two and four, **before** applying $n=-2\epsilon$. In particular
the two powers of the closed-index polynomial at rank four are
retained: the angular contraction of that term contains $n(n+2)$,
not just $n^2$. This check uses the low-level Wick rules rather than
the color-stripped ordered product.

Replays (run from a checkout with the existing ordinary Ward replay
dependencies and an `out/` directory):
```sh
OPENBLAS_NUM_THREADS=1 python check-bb-g4-vector-pentagon-hats.py
OPENBLAS_NUM_THREADS=1 python check-bb-g4-vector-pentagon-hat-wick.py
```

The barred finite parts, mixed graph families, lower source sewings and
bulk sewings are not included in the result tabulated here. In
particular this is not a value for the complete $s_1(bb)$ or its
cohomology class.

## Barred finite part at one rank-four projection

The companion ordered-chain replay also integrates the **barred**
numerator including all loop-degree terms at a single nonexceptional
projection. For the external states specified in the table, the ordered
exterior momenta are
$(1,0,2,0),(0,1,0,1),(1,-1,1,0),(0,1,0,2)$.
For each color probe there are 16 nonzero oriented pentagons, forming
eight reversal pairs. All reversal pairs agree individually after
integration. Each color probe gives 26 scalar box and 24 scalar
triangle distance classes with nonzero coefficients; the subtraction
scale logarithm has exactly the independently computed pole
coefficient. No scalar pentagon remains. Bubble logarithms and
rational terms are also kept.

The coefficient of every scalar master and logarithm, and the exact
rational remainder in the universal trace basis, are in
[out/bb-g4-ordered-vector-assembly.json](out/bb-g4-ordered-vector-assembly.json).
The field projection and source normalization are the same as in the
table above. The `unsubtracted_finite` entry includes the evanescent
finite contribution but not source or bulk subtraction. A useful lower
order control is that all three ordinary $g^3$ pure-vector box
coefficients from this ordered-chain contraction agree with the
independent full Wick calculation. That comparison is separate from
the $g^4$ reversal and pole checks. The rank-four $g^4$ calculation
still requires the other graph families and Ward sewing before one
can infer any cancellation of scalar masters.

Replay after creating the `out/` directory:
```sh
OPENBLAS_NUM_THREADS=1 python ordered-bb-vector-cycle.py
OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordered-vector-assembly.py
```

An additional independent full Wick replay retains the physical
external shifts and checks the complete barred numerator at the same
fixed loop vector on the displayed ordering and color probe
(1,1,2,2). Its 2,592 assignments sum to
`904531/2 - 364043*I/2`, exactly the ordered-chain numerator.
Run `python check-bb-g4-vector-pentagon-hat-wick.py --barred-routing`
to reproduce this routed evaluation.
