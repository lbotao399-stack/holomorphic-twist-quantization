# Contracted bb at g⁴: ordinary nonlinear source sewing

This is the nonlinear source part at the same off-shell color,
momentum and polarization probe as the
[four-field ordinary source calculation](bmhv-bb-g4-ordinary-mixed-ghost-antifield-upper.md).
The exterior order remains gauge ghost, minus gluino antifield,
first vector, and second vector. The lower diagrams are ordinary
three-leg source loops, whose sewn classical variation supplies
one extra power of the coupling. No coefficient is inferred from
the marked null.

## Which classical variations can contribute?

There are five nonzero color sewings at this probe: the second vector
and the ghost replacing a vector; the ghost and the minus antifield
replacing a gluino antifield; the first vector and the minus antifield
replacing a vector antifield by the rigid curvature derivative; both
vectors replacing a gluino by its rigid nonlinear variation; and both
vectors replacing a vector antifield through the Yang–Mills Euler
variation. The gauge-vector sewing with the first vector and the
rigid vector-antifield sewing with the second vector vanish by their
equal Lie algebra colors.

A two-field source would need one cubic classical variation to
produce three of the exterior fields. If the spectator is the ghost,
that variation would come from the gauge ghost antifield and would
have to contain the gluino antifield and two vectors; differentiating
the gauge-ghost action never gives that term. If the spectator is the
gluino antifield, the required variation is a gauge ghost and two
vectors; the gauge transformation of an ordinary field has at most
one vector, and the rigid curvature term has no gauge ghost. If the
spectator is a vector, the required triple is a gauge ghost, gluino
antifield and vector. The Euler monomials and the antifield variations
contain no such term. The auxiliary field is free in the untwisted
pure gauge action. A single exterior adjoint source is zero by color.
These exclusions use the classical field and antifield content,
not the marked amplitude.

## Cancellation after source assembly

The two gauge sewings have signed poles -6 and +6 and explicit
evanescent finite coefficients -1/2 and +1/2. All three remaining
sewings have zero pole and explicit evanescent finite coefficient.
These statements come from the split local integration and are
checked against the independently routed ordinary pole.

All 11 full-transfer boxes that remained in the upper subtotal
cancel coefficient by coefficient against the nonlinear sources.
Each gauge sewing supplies three box tags, the rigid vector-antifield
sewing supplies three, and the Euler vector-antifield sewing supplies
two. These sets are disjoint; the rigid gluino sewing carries no box. The source sum still has
six endpoint boxes, fifteen scalar triangle tags and eleven scale
logarithms. Its scale-independent rational term vanishes, but the
finite nonlocal source subtotal does not. The ordinary bulk
sewing is therefore needed for an independent physical match.

## Replay

From the repository root:

    replay_dir=$(mktemp -d)
    python research/physical-vector-sector-20261202/prepare-bmhv-g2-fields-replay.py "$replay_dir"
    OPENBLAS_NUM_THREADS=1 python "$replay_dir/stage36/ch3_2_3_5/check-bb-g4-ordinary-mixed-ghost-antifield-lower.py"

[Exact nonlinear source and source subtotal receipt](out/g4-mixed-ordinary-upper/complete-lower.json)
