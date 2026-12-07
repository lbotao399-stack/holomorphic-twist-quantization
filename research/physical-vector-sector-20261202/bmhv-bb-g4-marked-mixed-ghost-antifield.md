# Contracted bb at g⁴: the marked mixed two-vector coefficient vanishes

This is the one-rigid-ghost Majorana BMHV primitive marked calculation
for the contracted product of
\(b_A=-(\bar f_{++,A}+2it\lambda_A^{\ddagger-})/4\).
Here \(t\) is the commuting rigid SUSY ghost. The four exterior
legs in order are a gauge ghost (color \(C\)), a gluino antifield
(color \(D\)), a vector (color \(E\)), and a vector (color \(G\)).
The source colors are contracted. The exterior colors are
kept in general adjoint-trace form.

## Diagram census and integrations

The marked variation already carries the one rigid ghost. The
only available gluino-antifield vertex is therefore the ordinary
gauge antifield vertex. For a primitive cycle with the marked
cubic bulk gluino defect, one of the three gluino slots of that
defect would have to be exterior; this contradicts the requested
fields. The direct Wick census also finds no such bulk cycles.
Source-marked cycles have three, four, or five propagators:

| Marked topology | Ordered attachments per antifield component | Nonzero attachments before color, minus component |
| --- | ---: | ---: |
| Triangles | 8 | 8 |
| Boxes | 328 | 192 |
| Pentagons | 696 | 144 |

The external momentum degree of the possible ultraviolet
residue is zero, so this test retains all vector polarizations
without choosing external momenta. On every attachment,
independent shifted simplex and Cartesian angular integration
give the same numerator polynomial in the hatted dimension.
There is no hatted-dimension-degree-zero pole. The
finite part is the degree-one coefficient multiplied by -2,
from \(d-4=-2\epsilon\). The three antifield spin components other
than the minus component are already zero before applying any
color weights.

## Exact vector and color cancellation

Write the exterior Lie algebra elements as \(C,D,E,G\).
For a word in those letters its adjoint trace is the trace of
the ordered product of their adjoint actions. Resolving
quartic vertices into structure constants gives a connected
one-cycle color graph. Contract metric edges, peel off the
trees, and expand each adjoint action of a Lie bracket as a
commutator. Cyclicity and four-factor trace reversal leave
three words \(CDEG,CDGE,CEDG\); no numerical color specialization
is used for this reduction. A separate exact SU(2) contraction
checks all 81 exterior assignments per contributing color key,
and the three trace probes have nonzero determinant. A further
trace-dual matrix-unit replay verifies the reduced trace coefficients
for all 6561 exterior assignments per key in gl(3).

In signed engine units, the three topologies are proportional
to the same tensor: the difference of adjoint traces of
\(CDGE\) and \(CDEG\), times the antisymmetric vector-polarization
matrix
\[
 \begin{pmatrix}
 0&1&-i&0\\
 -1&0&0&-i\\
 i&0&0&-1\\
 0&i&1&0
 \end{pmatrix}.
\]
In triangle, box, pentagon order the multipliers are
\(1/2,-5/6,1/3\). Consequently the complete primitive marked
coefficient is zero for the full two-vector polarization tensor
and generic exterior adjoint colors. Individual topologies
are not zero. This does **not** yet verify the independent
ordinary source and bulk Ward sum at this coupling, nor the
two-open-color input operator.

## Replay

From the repository root:

    replay_dir=$(mktemp -d)
    python research/physical-vector-sector-20261202/prepare-bmhv-g2-fields-replay.py "$replay_dir"
    OPENBLAS_NUM_THREADS=1 python "$replay_dir/stage36/ch3_2_3_5/check-bb-g4-marked-mixed-ghost-antifield.py"
    OPENBLAS_NUM_THREADS=1 python "$replay_dir/stage36/ch3_2_3_5/audit-bb-g4-marked-mixed-topology.py" "$replay_dir/stage36/ch3_2_3_5/out/bb-g4-marked-mixed-ghost-antifield.json"

[Trace and diagram residue receipt](out/bb-g4-marked-mixed-ghost-antifield.json)
