# Contracted bb at g⁴: direct ordinary mixed four-field source diagrams

For the contracted source of the [g⁴ marked calculation](bmhv-bb-g4-marked-mixed-ghost-antifield.md),
take exterior legs ordered as gauge ghost, physical minus gluino
antifield, vector, vector. The SU(2) colors are (1,2,1,2). The incoming
momenta are (1,0,2,0), (0,1,0,0), (1,-1,1,0), and (0,1,0,4).
The independent momenta have determinant -4; the two vectors have
Cartesian component polarizations 0 and 1, respectively. The composite
source receives the negative sum of all four momenta. Neither the
marked zero nor an expected cancellation with bulk is input to this
calculation.

## Direct ordinary upper source integration

The linear Ward substitutions consist of the longitudinal vector
variation in the first slot; the rigid vector-antifield variation
in the second slot; and, at each of the two remaining slots,
the rigid gluino, vector-antifield Euler and antighost divergence
variations. The exterior ghost is odd and precedes all three of
the latter operators. The script keeps the two-curvature, original
minus source antifield, rigid curvature vertex, and gauge antifield
with quadratic mixing where allowed. Ghosts and antifields are not
removed before variation.

There are 44612 color-compatible attachments in the split
local replay, and 40164 in the pre-projected barred integration.
The external-tensor replays check the polarization projection
against full tensors before the integrals are reduced. A five-route
dimensional recurrence reduces pentagons to scalar boxes; the
calculation keeps all box, triangle and logarithm coefficients
until the different source packets have been added. Every
doubled-route numerator vanishes at the corresponding soft
point, checked before its integral is reduced.

The split local result and the independent routed reduction
give pole zero. The explicit hatted finite coefficient is also
zero. The finite barred upper expression is **not** zero. Of
26 distinct scalar box tags that enter the upper decomposition,
9 cancel in the upper sum. The remaining 17 consist of 11
full-transfer tags and 6 endpoint tags; there are also 23
triangle tags and 13 logarithms of external scales. The complete
upper receipt supplies these exact rational complex coefficients,
rather than setting them to zero on the basis of the marked answer.

This computation is only the four-field ordinary source part.
The nonlinear lower-valence source and bulk sewings at this same
probe remain to be independently enumerated and integrated.

## Replay

From the repository root:

    replay_dir=$(mktemp -d)
    python research/physical-vector-sector-20261202/prepare-bmhv-g2-fields-replay.py "$replay_dir"
    OPENBLAS_NUM_THREADS=1 python "$replay_dir/stage36/ch3_2_3_5/check-bb-g4-ordinary-mixed-ghost-antifield-upper.py"
    OPENBLAS_NUM_THREADS=1 python "$replay_dir/stage36/ch3_2_3_5/assemble-bb-g4-ordinary-mixed-ghost-antifield-upper.py"

[Complete upper diagram receipt](out/g4-mixed-ordinary-upper/complete-upper.json)
