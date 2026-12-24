# Direct BMHV vector hexagons for the open relative derivative at $g^5$

This is one **ordinary incoming** one-loop sector in the physical Majorana
calculation, prior to source/output subtraction. It is neither the primitive
marked sum nor the renormalized one-loop differential.

## Insertion and exterior data

The signed insertion in the replay is
$-\frac14[(\nabla_{+\dot1}\widehat f)_A\widehat f_B -
\widehat f_A(\nabla_{+\dot1}\widehat f)_B]$, with
$\widehat f_A=\bar f_{++,A}+2i\lambda_A^{\ddagger-}$ at unit rigid
coefficient and $b_A=-\widehat f_A/4$. Only the two linear-curvature
slots and the ordinary derivative appear on this topology; converting the
signed insertion to the literal relative two-$b$ operator multiplies
every coefficient here by $-1/4$.

For this fixed SU(2) projection, $(A,B)=(1,2)$. The color sequence
before permutation is $(1,2,3,1,2)$, with five barred exterior momenta
$(1,0,2,0),(0,1,0,1),(1,-1,1,0),(0,1,0,2),(1,1,-2,1)$.
The respective exterior polarizations before sewing are
$(0,0,1,0),(1,0,0,1),(0,1,1,-1),(0,0,1,1),(1,1,1,-1)$.
The first is sewn with the linear rigid variation of the vector field.
The ring contains five ordinary cubic Yang-Mills vertices, one per
exterior leg. Both placements of the source derivative and both
orientations are kept. The other incoming sectors are not included.

## Direct local coefficients

The signed pole (coefficient of $1/\epsilon$) and the explicit-hat
finite term, in units $g^5/(4\pi)^2$, are respectively
$-13/6$ and $13/30$ (literally $13/24$ and $-13/120$ for the two-$b$
operator).
Both are extracted from direct numerator contractions with the BMHV
action. The explicit-hat term is not the full finite part.
There are 32 ordered nonzero numerator rows (32 routes up to shifts).
The hatted loop vector is represented by one formal direction: both
source ends are barred, and a hatted segment can only be entered and
left via that loop vector. There is no separate free hatted trace on
this topology. The angular integral still uses $d=4-2\epsilon$. The
zero-hat component agrees with the fully barred numerator coefficient
by coefficient on every route.
200 cubic-vertex index/shift tests and an independent
evaluation at four loop momenta for each complete routed
numerator supplement this check. All 32 barred numerator rows also pass exact reversal.
Both Cartesian UV Taylor expansion and numerator shift
by Feynman parameters give the same angular residues on every
hexagon and pinched pentagon.

## Six to five denominators without a four-dimensional substitution

Write the six inverse propagators as $D_i=(\ell+r_i)^2$,
where $r_i$ is barred and the total $\ell^2$ includes the hat
part. A null vector of the matrix with columns $(1,r_i)$, normalized
by $\sum_i c_i r_i^2=1$, gives the exact identity
$1=\sum_i c_i D_i$. The UV pole of the resulting 168 grouped
pentagons reproduces the direct hexagon pole. The pentagons have
a rank-eight numerator even though their superficial logarithmic
rank is six, so their UV pole requires the second denominator Taylor
term, including the terms where both linear factors come from
one denominator. In the parameter-first calculation the same
coefficient includes the quadratic numerator shift and the first
expansion in the simplex mass. Dropping the latter does not reproduce
the direct pole.

There are two geometrically exceptional orders at these specific momenta
([[3, 1, 4, 2, 0], [0, 2, 4, 1, 3]], zero-based exterior-slot labels) for which the null vector
has zero contraction with the squared shift norms. Both orientations
have zero color before integration for this projection. No reduction by a
zero constant is used, and no corresponding disappearance is asserted
for arbitrary open colors.

Replay with:

    python replay-open-derivative-g5-ordinary-vector-hexagons.py out/hexagons.json

The compact receipt records the exact per-route poles and hat-finite
terms and the SHA-256 of the full routed numerator replay. The latter also
contains the pinched pentagon numerators for subsequent finite reduction.
Regular finite masters, lower incoming topologies, outgoing vertices,
bulk terms, and all $g^5$ counterterms remain to be assembled.
