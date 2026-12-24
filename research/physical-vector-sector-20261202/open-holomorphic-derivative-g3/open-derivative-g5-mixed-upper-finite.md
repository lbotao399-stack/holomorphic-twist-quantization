# Complete finite upper mixed linear incoming packet at \(g^5\)

The two [upper mixed incoming replacements](open-derivative-g5-mixed-upper-grouped-reduction.md)
are now integrated at the fixed SU(2) open-color relative-derivative
projection. Both have nonzero finite amplitudes and exactly zero UV
pole, scale logarithm, and explicit hatted finite term. The following
tables give the full Gaussian-rational scalar coefficients for this
packet, in signed curvature-source units \(g^5/(4\pi)^2\).
Multiply by \(-1/4\) for the literal relative two-\(b\) operator.

- [Vector-antifield finite amplitude](open-derivative-g5-mixed-upper-finite-vector-antifield.json).
- [Shifted-antighost finite amplitude](open-derivative-g5-mixed-upper-finite-antighost.json).
- [Sum with the separately integrated pure-vector linear incoming amplitude](open-derivative-g5-vector-and-upper-mixed-exact.json).

At \(\mu^2=1\), the literal vector-antifield finite value is
\(-1.81509553-4.29405340i\) and the shifted-antighost finite value
is \(0.41278325+0.50965184i\), in the same units. These are
[numerical evaluations](open-derivative-g5-mixed-upper-finite-numerical-readout.json)
of the exact scalar tables, not inputs to the reduction.

Each channel has 141 nonzero scalar box coefficients and 81 nonzero
triangle coefficients. The upper mixed sum and the pure-vector
packet have the same support in both bases. Adding the upper mixed
sum to the pure-vector packet does **not** cancel any entire box or
triangle coefficient. The literal pole is still \(7/(3\epsilon)\)
in this partial incoming sum. At \(\mu^2=1\), the literal finite
value of this partial sum is \(-7.58664876-0.18956383i\);
separate numerical quadrature and addition of the three families
agree with quadrature on the merged table to within \(2\times10^{-12}\). The mixed lower topologies, other
linear replacements, nonlinear incoming, outgoing, and bulk items
have not been included, so this is not a locality statement about
the full Ward identity and not a renormalized \(s_1\).

## Verification

The [complete journal audit](open-derivative-g5-mixed-upper-finite-audit.json)
checks all 368 shared geometries and all 700 channel-resolved rows.
Each row's pole agrees with the independent numerator Taylor
calculation, its scale logarithm has that same coefficient, and every
scalar-master label agrees with the canonical distance geometry of
its sample shifts. Both channel pole sums vanish exactly in the
independent pole table and in the dimensional master reduction.
The independent direct Schwinger integrations of one
[vector-antifield route](open-derivative-g5-mixed-upper-direct-parameter.md)
and one [shifted-antighost route](open-derivative-g5-mixed-upper-complete-numerators.md)
remain checks before, not after, imposing any Ward relation.

To reproduce the packaged tables after the grouped run:

    python audit-open-derivative-g5-mixed-upper-grouped-journal.py out/grouped-pinches.json out/grouped-uv.json out/grouped-masters.jsonl out/grouped-audit.json
    python export-open-derivative-g5-mixed-upper-channel-receipts.py out/grouped-masters.json out/grouped-audit.json out/finite
    python combine-open-derivative-g5-vector-and-upper-mixed.py open-derivative-g5-ordinary-vector-complete-receipt.json out/grouped-masters.json out/grouped-audit.json out/vector-and-upper-mixed.json
