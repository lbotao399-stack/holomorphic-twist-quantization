# Contracted bb at g³: direct marked gauge ghost, gluino antifield, and vector

This computes the **primitive marked** contribution in pure Majorana
BMHV `N=1` SYM, in the projected prescription of the two-field replay.
It does not use an ordinary Ward result to infer any coefficient.
The inserted operator is the contracted product of
`b_A = -(bar f_{++,A} + 2 i t lambda_A^{‡-})/4`, where `t` is the
commuting rigid ghost. The exterior legs, in this order, are the
ordinary gauge ghost of momentum `p` and color `C`, the gluino antifield
of momentum `q` and color `D`, and the vector of momentum `r` and color
`E`. The insertion takes transfer `-p-q-r`. There are no special
kinematic or exterior equation-of-motion restrictions on this local
coefficient. Color signs use the same real SU(2) orientation as the
two-rigid comparison, with `f_{123}=1` and `C_adj=2`.

## Diagram sum

The single rigid ghost is already in the marked variation. Hence no
minus-antifield spectator from the source and no rigid antifield
vertex belongs to this degree. A gauge gluino-antifield vertex is
required to supply the exterior antifield. It has the antifield
exterior and the gluino and ghost on the cycle; it cannot also carry
the exterior ordinary ghost. At this order the contributing primitive
cycles are:

| Marked source and cycle vertices | Ordered attachments per antifield component |
| --- | ---: |
| Bilinear source; three-gluon, ghost–vector, gauge gluino-antifield | 32 |
| Cubic source; ghost–vector, gauge gluino-antifield | 12 |
| Bilinear source; two ghost–vector, gauge gluino-antifield | 4 |
| Bilinear source; gluino–vector, gauge gluino-antifield, ghost–vector | 8 |

A bulk cubic gluino defect gives no allowed primitive cycle. Together
with the mandatory gauge antifield vertex it leaves at most one
ordinary cubic vertex at this coupling order. If that vertex is a
ghost–vector vertex, the defect has no second fermionic neighbor. If
it is a gluino–vector vertex, there is no place on the cycle for the
exterior ordinary ghost. The code enumerates the other gauge and
quartic alternatives as well.

For each attachment, independently shifted simplex integration and
Cartesian angular integration give the same exact polynomial
(including its formal hatted-dimension power) before color
substitution. The needed parameter polynomial has degree at most one,
so simplex averaging of that polynomial is evaluation at the
barycenter. There is no unmarked `1/epsilon` residue in any of these
attachments. The two possible color topologies are reduced before
applying any exterior colors: an adjoint triangle or a doubled
adjoint edge attached to a trivalent branch. Both reductions were
checked against direct trace-dual matrix units for all 729 exterior
triples in `gl_3` for each realized color key.

Only the physical minus gluino antifield survives. Normalize by
`t g^3 C_adj f_{CDE}/(4 pi)^2`, and keep the four vector components in
the Cartesian conventions of the replay. The marked coefficient is
[
 rac{1}{48}
 left(i p_1+p_2,;-i p_0+p_3,;-p_0-i p_3,;-p_1+i p_2
ight).
]
The terms proportional to `q` and `r` cancel between the first and
second lines of the table, for every vector component. Relative to
the vector written inside the parentheses, the four diagram classes
leave `1/96, 1/48, 1/96, -1/48` times the indicated normalization.
The minus engine coordinate is the negative of the physical
antifield coordinate. The factor multiplying the signed engine
amplitude is thus `+1/4`, as in the g² mixed row.

This is a marked target for a **separate ordinary off-shell Ward
assembly**. In particular it is not a proof of completion of the
finite source-partner/bridge subtraction or of all of `s_1(bb)`.

## Replay

From the repository root:

    replay_dir=$(mktemp -d)
    python research/physical-vector-sector-20261202/prepare-bmhv-g2-fields-replay.py "$replay_dir"
    OPENBLAS_NUM_THREADS=1 python "$replay_dir/stage36/ch3_2_3_5/check-bb-g3-marked-mixed-ghost-antifield.py"

[Exact residue receipt](out/bb-g3-marked-mixed-ghost-antifield.json)
