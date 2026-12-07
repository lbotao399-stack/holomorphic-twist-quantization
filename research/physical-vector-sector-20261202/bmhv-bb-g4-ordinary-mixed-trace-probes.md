# Complete exterior-color comparison for one mixed quartic Ward probe

This calculation extends the
[original ordinary bulk completion](bmhv-bb-g4-ordinary-mixed-ghost-antifield-bulk.md)
for contracted \(bb\) at one off-shell momentum and polarization
projection. The exterior order is the gauge ghost, minus-gaugino
antifield, and two vectors. Momenta and vector polarizations are
unchanged from the original comparison. The new independent ordinary
Ward sums at \(SU(2)\) colors \((1,1,2,2)\) and \((1,2,2,1)\) both
give zero, as did the original colors \((1,2,1,2)\). The full
ordinary comparison at this kinematic projection has no exterior-color
restriction. It still has a kinematic and polarization restriction,
and it is not a calculation with two uncontracted input colors.

## Actual graph changes

In every row, the Wick contractions for the upper source, the
nonlinear lower source, and the bulk loops with explicitly
differentiated tree-source vertices are recomputed at the stated
colors. The mixed source Ward expansion varies the gauge connection,
gaugino antifield, vector antifield, gluino, and antighost where the
ordered exterior species permit it. In the \((1,1,2,2)\) row the
gauge variation of the minus antifield and the two-vector
commutator sewings vanish by equal colors, while both nonlinear
gauge-vector sewings and both rigid vector-antifield sewings survive.
In the \((1,2,2,1)\) row which vector supplies each of the two
nonlinear one-vector sewings is exchanged relative to the original
color row. The generator also reevaluates the allowed bulk tree
spectators at each color. The marked result is read only after
summing independently calculated ordinary diagrams.

| Ordered exterior colors | Lower source sewings | Bulk tree sewings | Full-transfer boxes canceled by lower source | Remaining boxes / triangles / subset logs canceled by bulk |
|---|---:|---:|---:|---:|
| \((1,1,2,2)\) | 4 | 9 | 12 | 6 / 15 / 13 |
| \((1,2,1,2)\) | 5 | 11 | 11 | 6 / 15 / 13 |
| \((1,2,2,1)\) | 5 | 11 | 11 | 6 / 15 / 13 |

The pole, the explicit evanescent finite remainder, and the
barred finite part of the full ordinary sum each vanish on every row.
All fifteen nonempty exterior subset momenta have different
positive squares. The exact reduction was repeated with each logarithm
labeled by the corresponding subset *within* the reducer. Thirteen
subset labels survive in the source subtotal and cancel individually
against bulk. The previous \((1,2,1,2)\) untagged expression
had eleven logarithms after evaluating their arguments. Substituting
the numerical squares back into the tagged calculation reproduces
the untagged upper, combined source, and bulk results separately.
No arithmetic relation between these logarithms is needed.

## Why the three color checks suffice on this projection

A connected adjoint one-loop color graph has one cycle. Resolve
quartic vertices into pairs of structure constants and collapse
tree attachments as iterated commutators in the adjoint action.
Expanding the commutators gives traces of four adjoint matrices.
With \(C,D,E,G\) the ordered exterior color labels, cyclicity and
reversal reduce the traces to the three words \(CDEG,CDGE,CEDG\).
This includes the tree terms sewn to the ordinary bulk loops.
The replay derives the integer color matrix for the three rows in
the same order as the table:
\[
 \begin{pmatrix}1&1&0\\0&1&1\\1&0&1\end{pmatrix}.
\]
Its determinant is \(2\), so three independently vanishing ordinary
coefficients imply zero for each universal trace coefficient. This
linear inference does not extrapolate the momentum dependence of the
ordinary diagrams. The separate
[direct marked calculation](bmhv-bb-g4-marked-mixed-ghost-antifield.md)
is zero already for general exterior momenta and polarizations.

## Replay and receipts

Use the [materializer](prepare-bmhv-g2-fields-replay.py) and
run the following in the resulting calculation directory.
The original \((1,2,1,2)\) untagged complete results are pinned;
only its exact upper Wick numerators are regenerated below.

```sh
export OPENBLAS_NUM_THREADS=1
python check-bb-g4-ordinary-mixed-ghost-antifield-upper.py --stage wick
for i in 0 2; do
  python replay-bb-g4-ordinary-mixed-trace-probes.py --probe "$i"
done
for i in 0 1 2; do
  python replay-bb-g4-ordinary-mixed-trace-probes.py --probe "$i" --stage reduce --tagged
  python replay-bb-g4-ordinary-mixed-trace-probes.py --probe "$i" --stage check-tags
done
python replay-bb-g4-ordinary-mixed-trace-probes.py --stage trace --tagged
```

[Trace comparison](out/g4-mixed-trace-probes/traces-tagged.json) ·
[Subset labels for colors 1122](out/g4-mixed-trace-probes/1122-tagged/retagged-check.json) ·
[Subset labels for colors 1212](out/g4-mixed-ordinary-upper-tagged/retagged-check.json) ·
[Subset labels for colors 1221](out/g4-mixed-trace-probes/1221-tagged/retagged-check.json)
