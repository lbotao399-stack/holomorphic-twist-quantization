# General Lie-algebra color of the marked BMHV g³ minus-antifield tensor

This is the marked one-loop contribution to the **color-contracted**
completed \(bb\) source in untwisted, pure Majorana \(\mathcal N=1\)
SYM. The three exterior colors remain free. It does not compute the
insertion with two open source colors or replace the ordinary Ward
subtraction. The external fields, in order, are
\(\bar\lambda^C,\lambda^{\ddagger-,D},V^E\).
Define \(C_{\mathrm{adj}}\) by
\(-\operatorname{tr}_{\rm adj}(\operatorname{ad}X\,\operatorname{ad}Y)
=C_{\mathrm{adj}}\langle X,Y\rangle\) on a simple factor, with the
same pairing as in the source. Apply the result separately to each
simple factor; an abelian factor gives zero.

The angular-average and shifted Feynman-parameter calculations are
replayed for each actual Wick attachment. After eliminating color
deltas, each nonzero residue has the canonical color key
\[
 \sum_{i,j,k}f_{Cij}f_{Dik}f_{Ejk},
 \qquad f_{XYZ}=\langle X,[Y,Z]\rangle ,
\]
written in a self-dual basis (or with the corresponding inverse pairings).
Its sign from permuting the original ordered slots is kept in the
kinematic coefficient. The displayed key equals
\(-\operatorname{tr}_{\rm adj}(\operatorname{ad}C\,\operatorname{ad}D\,
\operatorname{ad}E)\). Invariance makes adjoint matrices skew with
respect to the pairing, and reversing and cycling the trace makes
\(\operatorname{tr}_{\rm adj}(\operatorname{ad}C\,\operatorname{ad}D\,
\operatorname{ad}E)\) antisymmetric under \(D\leftrightarrow E\).
Taking half the commutator therefore gives
\(C_{\mathrm{adj}} f_{CDE}/2\) for the displayed key. No symmetric
invariant of three exterior colors enters this marked sum.

With \(t\) the commuting rigid ghost, after stripping
\(t^2g^3 C_{\mathrm{adj}} f_{CDE}/(4\pi)^2\), the only nonzero rows are
\[
\begin{array}{c|rrrr}
 & V_0&V_1&V_2&V_3\\\hline
\bar\lambda_{\dot1}&0&5i/8&5/8&0\\
\bar\lambda_{\dot2}&-5/8&0&0&-5i/8
\end{array}
\]
with no exterior momentum dependence. The exact replay retains the
operator and bulk insertions as separate groups. Its open exterior color
tensor is also checked directly for all 729 matrix-unit assignments in
\(\mathfrak{gl}_3\), contracting each internal \(E_{ij}\) with its
trace-dual \(E_{ji}\). With the trace pairing that test has
\(C_{\mathrm{adj}}=-6\) on the traceless factor. The compact real
\(SU(2)\) basis used by the prior calculation instead has
\(C_{\mathrm{adj}}=2\), \(f_{123}=1\), giving the already verified \(5/4\)
rather than \(5/8\) after color substitution. These differing numbers
follow from the pairing, not a change to the insertion.

The independently integrated ordinary Ward tensor for this row still
has the scope of its [two fixed rank-three geometries](bmhv-bb-g3-minus-antifield-polarization-basis.md).
The general color reduction here was applied to the marked diagrams,
not to all ordinary Ward partners.

## Replay

In the prepared replay worktree, after generating the pinned marked
receipt, run

    OPENBLAS_NUM_THREADS=1 python check-bb-g3-marked-minus-antifield-general-color.py

See [exact receipt](out/bb-g3-marked-minus-antifield-general-color.json).
