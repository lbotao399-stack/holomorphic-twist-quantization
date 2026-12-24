# Upper mixed incoming cycles: zero pole and zero explicit evanescent term at \(g^5\)

This result is for the linear two-curvature source in
\[
(\nabla_{+\dot1}b)_A b_B-b_A(\nabla_{+\dot1}b)_B,qquad
b_A=-\tfrac14(\bar f_{++,A}+2i\lambda_A^{\ddagger-}),
\]
with one ordinary vector-antifield or shifted-antighost incoming
replacement. The probe is the same open-color SU(2) Euclidean probe as the
[ordinary vector hexagons](open-derivative-g5-ordinary-vector-hexagons.md).
The ordinary sewings at the replaced vector use \(-p^2 V\) and
\(-i p\cdot V\), respectively; the physical external gluino is left
unmodified. Placement 2 of the shifted antighost is zero because the
corresponding vector is transverse.

## Local terms

The upper cycles have five cubic vertices, the two-slot source, and
one valence-two ghost–gluino mixing vertex. There are seven
propagators, not six: the zero transfer through the mixing vertex
duplicates one momentum shift. All six different shifts are
nonexceptional in this probe.

The three powers of momentum at the source come from the two linear
curvatures and the relative derivative. Each Majorana propagator
has one power of momentum, barred or hatted. There are as many of
these propagators as cubic gluino–gluon vertices: one Majorana slot
is external and the mixing supplies one additional internal
Majorana slot. Each cubic ghost or Yang–Mills vertex contributes
at most one power, including any explicit hatted derivatives.
The mixing contributes one more, and the cubic vector-antifield
vertex contributes none. Thus the numerator has total loop degree
at most eight in the vector-antifield channel and nine in the
shifted-antighost channel. Both are strictly below the logarithmic
UV degree \(2\cdot7-4=10\), even before projection.

At the repeated shift the mixing derivative itself vanishes with
the common momentum. A massless doubled denominator is then at
worst of order the inverse third power of the distance to that shift,
which is locally integrable near four dimensions. Each other isolated
shift has only one denominator and is locally integrable as well.
Thus no IR pole can turn an evanescent numerator into a finite term.
**Both the Laurent pole and the finite term from explicit hatted
numerators vanish for the upper mixed cycles, but the barred finite
integrals remain to be summed.** No inference about lower source
topologies is made here.

## Exact checks for the finite replay

- Four nonzero ordered vector-antifield word records (two orientation
  pairs) give eight directly contracted numerator routes. All eight
  match their reverse after the affine loop shift, vanish at the
  doubled-line soft point, and have zero barred pole from exact
  Cartesian expansion independently of the degree bound
  ([receipt](open-derivative-g5-mixed-upper-sampled-local-receipt.json)).
  These are the first vector-antifield placement with ordered vertex
  sequences `dcccmf`, `dcmfff`, and their reverses, in the replay's
  internal labels. Three selected replays with the hatted propagator
  branch pruned in the barred pass agree term by term with the
  unpruned contractions
  ([Wick controls](open-derivative-g5-mixed-upper-wick-control.json)).
- Among 120 exterior orderings, 118 have an affine relation for the
  six full inverse propagators with a nonzero constant. The two
  homogeneous relations occur in color-zero orderings in both
  source orientations. Indeed each cubic color factor is the
  same structure constant up to slot permutations, the mixing
  carries the color identity, and both open entries of the
  resulting adjoint matrix product vanish for those orderings
  ([affine geometry receipt](open-derivative-g5-mixed-upper-affine-receipt.json)).
  The relation pinches one inverse propagator at a time; a squared
  propagator loses just one power if its own shift is pinched.
- The lower-order control reproduces all 90 archived soft-limit,
  barred pole, and orientation tests at \(g^4\)
  ([local regression](open-derivative-g5-mixed-upper-g4-regression-receipt.json)). The new sparse
  reducer also matches both Laurent coefficients of four selected
  archived doubled \(g^4\) routes in exact arithmetic
  ([Laurent regression](open-derivative-g5-mixed-upper-g4-sparse-receipt.json)).

This is not the final incoming amplitude and is not a result for
the full one-loop supercharge. The complete barred finite mixed sum
must be computed before assembling the incoming Ward packet.

## Replay

Use the pinned Wick engine and the established \(g^4\) mixed packet
as a regression input:

    python replay-open-derivative-g5-ordinary-mixed-upper.py 4 out/control.json --journal out/unused.jsonl --control out/open-relative-g4-mixed-pentagons.json --control-size 4
    python check-open-derivative-g5-mixed-upper-affine-geometry.py out/geometry.json
    python replay-open-derivative-g5-ordinary-mixed-upper.py 5 out/mixed.json --journal out/mixed.jsonl
    python check-open-derivative-g5-ordinary-mixed-upper.py out/mixed.json out/local.json
    python reduce-open-derivative-g5-ordinary-mixed-upper.py out/mixed.json out/master.json --journal out/master.jsonl

A journal entry with a negative site count applies the degree proof
to the hatted pass while preserving the separate barred contraction.
The complete finite run is journaled independently.
