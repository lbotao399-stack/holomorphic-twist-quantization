# Two ordinary holomorphic derivatives: the bare highest ghost-pair row

Compute the `g^4` operator and bulk cuts for the physical projection of
`c^A partial_{+ dot+}^2 (f_{++B} + 2 i lambda^{ddagger -}_B)`.
The exterior fields are two ordered antigluinos and two vectors.
The retained component has zero external Taylor degree. The
derivatives act on the complete curvature letter, including its
nonlinear summands. The FP ghost is set to zero only after the cuts
are evaluated. Normalizations and the engine-to-paper factor
`2 i` are as in the [one-derivative calculation](README.md).

The enumeration records 3,091 candidate vertex words. Of the
nonzero ordered attachment records before aggregation there are
400 operator and 800 bulk records. In the open color representation
using products of the structure constants, the pole vanishes in
each stored aggregate, in both cut families. The 24 open color
expressions from the bulk cut also sum to zero separately. The
operator cut supplies the nonzero finite terms. These are
[bare coefficients](cdd0-sum.json), prior to a choice of an
additional relative order-two finite pair term.

As an exact check, evaluate the open color contractions with
`C^A_{BC} = epsilon_{ABC}` for SU(2). The color tuple lists the
ghost, the curvature, the two antigluinos and the two vectors.
For tuple `(1,1;1,1;2,2)), take the first and second standard
antigluino spinors and both vector polarizations along the first
retained component. The coefficient is
`-2/3` in units of `g^4/(4 pi)^2`. Of 729 external color tuples,
all poles vanish and 180 have a nonzero finite polarization
polynomial. The [receipt](cdd0-su2.json) checks both external
fermion antisymmetry and vector symmetry at every color, including
zeros. These color contractions and polarization polynomial
checks are exact; the Wick tensor stage uses the numerical
Stage 25 engine with scaled dyadic checks.

Independently move one or both derivatives onto the ghost in
one nonzero operator word and two nonzero bulk words. The
[288 exact comparisons](cdd0-split.json) reproduce the signs
`-1` and `+1`, respectively. This uses the actual vertex
placements before summation. It is a zero-exterior-degree
routing test, not the value of the renormalized curvature
Ward variation.

The printed lower-order finite pair terms constrain total
derivatives but do not specify a new relative order-two seed.
This result does not assign one, nor compute the lower coupling
powers of the two-derivative row, or the full BV differential.

## Replay

From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python stage40/ghost/graphs_two_derivatives.py 0 stage40/ghost/cdd0.json
python stage40/ghost/sum_two_derivative_cuts.py stage40/ghost/cdd0.json stage40/ghost/cdd0-sum.json
python stage40/ghost/check_two_derivative_su2.py stage40/ghost/cdd0-sum.json stage40/ghost/cdd0-su2.json
OPENBLAS_NUM_THREADS=1 python stage40/ghost/check_two_derivative_split.py stage40/ghost/cdd0.jsonl stage40/ghost/cdd0-split.json
```

The completed unaggregated JSON has SHA-256
`1908f09a5a24c4c89d7b0fa1e873e5f81e1c1d93c7c4fd2c0169abb31eb8097f`.
