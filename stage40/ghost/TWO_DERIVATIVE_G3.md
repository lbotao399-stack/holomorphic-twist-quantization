# Two ordinary holomorphic derivatives: the bare g^3 ghost-pair row

The insertion is
`c^A partial_{+ dot+}^2 (f_{++B} + 2 i lambda_B^{ddagger -})`.
The retained exterior is two ordered antigluinos and one vector,
so the local coefficient at `g^3` has external Taylor degree one.
Their momenta are independent before restriction onto the
holomorphic components; no zero insertion transfer is imposed.

The run completes all 531 candidate Wick words. The nonzero
unprojected words contain 72 operator and 144 bulk ordered
attachment records. After projection, the pole of either cut
and the bulk finite part vanish on each of the six stored
contractions of three structure constants. The [open-color sum](cdd0-g3-sum.json)
gives the six finite polynomials of the operator cut separately.

For example, assign ghost and curvature colors `A=B=1`,
ordered antigluino colors `1,2` with polarizations `(1,0),(0,1)`,
and vector color `3` with polarization `(1,0)`. For the
`+ dot+` momentum components `p,q,r` of these three exteriors
in order, the coefficient is `i (-p/3 + q/6 - 5 r/6)`
in units of `g^3/(4 pi)^2`, using `partial -> i p`.
The [SU(2) receipt](cdd0-g3-su2.json) checks the signed
exchange of the two fermions including their momenta, and
independently sums the two cut families. It makes 972 comparisons
on all 243 color configurations; 60 have a nonzero polynomial.

For this one fixed-direction, ordinary-derivative, projected
mixed row the bare powers are now [g^2](TWO_DERIVATIVE_G2.md),
g^3 here, and [g^4](TWO_DERIVATIVE_BARE.md). The insertion with
two derivatives is not a full two-curvature amplitude. The
support in coupling follows from one-loop vertex counting:
a connected ring has two half-edges at its insertion and at
each interior vertex. At these orders the gaugino pair appears
first at `g^2`; an additional ordinary exterior vector has one
additional power of `g). The local dimension of this insertion
in the retained channel permits at most two exterior vectors
before the number of ordinary exterior derivatives would
be negative. The calculation does not renormalize the new
relative pair, impose a full off-shell BV Ward identity, or
claim a heat-kernel result.

```sh
OPENBLAS_NUM_THREADS=1 python stage40/ghost/graphs_two_derivatives_lower.py 3 stage40/ghost/cdd0-g3.json --directions 0 0
python stage40/ghost/sum_two_derivative_cuts.py stage40/ghost/cdd0-g3.json stage40/ghost/cdd0-g3-sum.json
python stage40/ghost/check_two_derivative_g3_su2.py stage40/ghost/cdd0-g3-sum.json stage40/ghost/cdd0-g3-su2.json
```

The unaggregated JSON has SHA-256
`a02569b60b29c62a7b4403344ee2340a63f56ec23ed528e489fae71d87f0993e`.
