# Complete barred ordinary upper source at the rank-three g4 probe

The 116 pure-vector routed numerators have now been integrated at
the *same* nonexceptional rank-three assignment used for the
gluino-pair, antifield/antighost and rigid-plus source families.
This includes the nonlinear curvature source and quartic gauge
vertices, not only the four-cubic vector pentagon. The pure-vector
sum has pole $16-4i$ in signed source-engine normalization, 25
scalar box distance classes and 21 scalar triangle classes. Its
box coefficients agree separately with the independent maximal
cut ledger for each of all 28 distance classes, including zeros.

The complete ordinary **barred upper** source is the sum of that
pure-vector result, the three gluino-pair sewings, the three
transverse vector-antifield/antighost sewings, and the rigid-plus
source. The other two upper families are zero because the exterior
minus Euler projection vanishes at these kinematics. The sum has
pole $16-4i$, 17 nonzero box classes, 19 triangle classes, bubble
logarithms and rational terms. Its subtraction-scale logarithm
has the same coefficient as its pole. Every scalar box coefficient
matches the separately established full-transfer and endpoint
ledgers. In particular the 17 surviving upper coefficients do not
assert cancellation by themselves; the remaining source and
bulk cuts cancel them only when those separately computed
contributions are added.

This receipt does not include the pure-vector explicit
evanescent finite result. For the other nonzero upper families
the separate hat-inclusive local calculations give zero explicit
hat terms. It also does not include the rest of the lower or bulk
finite amplitudes or the finite counterterm/BV assembly.

[Pure-vector finite result](out/bb-g4-upper-vector-0.json) ·
[Exact box-ledger cross-check](out/bb-g4-upper-vector-0-finite-check.json) ·
[Combined barred upper result](out/bb-g4-ordinary-upper-barred-combined.json)

    export OPENBLAS_NUM_THREADS=1
    python check-bb-g4-ordinary-remaining-upper.py --family vector --stage reduce
    python check-bb-g4-ordinary-upper-finite-family.py vector
    python combine-bb-g4-ordinary-upper-finite.py --barred-only

## Explicit evanescent completion of the upper source

The separate local angular replay has now computed the pure-vector
explicit hat term. It sums 139,520 Wick attachments for the
nonprimitive topologies and the exact leading extra-dimensional
numerators of 16 oriented four-cubic chains. Its barred pole is
$16-4i$, independently reproducing the full tensor reduction.
The explicit evanescent finite term is $25/4-25i/16$ in signed
source-engine normalization. Each topology is checkpointed and
the completed replay reproduces the same sum without recomputing a
sequence. The four-cubic angular shortcut is only used for the
leading pure-vector chain; quartic gauge and nonlinear curvature
terms use full BMHV Wick rules.

An additional independent 16-attachment contraction of the literal
source-engine quartic tree tensor gives $-4+i$ on this vector
projection. Multiplication by the known upper pole factor
$-2C_{\rm adj}=-4$ gives $16-4i$, the independently integrated
barred pole. This tree check is a normalization check, not the
source of the pole or of the evanescent finite term.

After adding the explicit hat contribution, the complete ordinary
upper source at this particular probe is in
[out/bb-g4-ordinary-upper-finite-combined.json](out/bb-g4-ordinary-upper-finite-combined.json).
The pure-vector hat receipt is
[out/bb-g4-upper-vector-0.hat.json](out/bb-g4-upper-vector-0.hat.json).
The complete lower and bulk finite terms, local counterterms and
full BV Ward sum remain outside this result.

    OPENBLAS_NUM_THREADS=1 python check-bb-g4-vector-upper-local-uv.py
    OPENBLAS_NUM_THREADS=1 python check-bb-g4-quartic-upper-tree-pole.py
    OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordinary-upper-finite-family.py vector
    OPENBLAS_NUM_THREADS=1 python combine-bb-g4-ordinary-upper-finite.py
