# Neutral SU(3) test with Cartan exterior fields

This is a fixed one-derivative mixed-momentum test of the BMHV calculation.
It retains the Cartan Ward simplifications in a component outside the
adjoint input channel.

Use the trace pairing and let
\(H=\operatorname{diag}(1,0,-1)\). Take the three exterior colors to be
\(C=D=E=H\), with the spin and momentum projection of the
[open-color calculation](relative-open-color-polynomial.md). Take the
signed sum of the three relative operators with input color pairs
\((E_{12},E_{21})+(E_{23},E_{32})-(E_{13},E_{31})\).
There is no extra wedge normalization. The sum of input brackets
vanishes, and each pair has zero total weight under \(H\).
If \(r=h_i-h_j\) is the root weight, the three middle-bracket rows
on \((E_{ij},E_{ji})\) all equal \(-2r^3\).
Thus they are \(-2,-2,-16\) for the individual pairs, and \(12\) for
each signed sum. The local result is \(+48ab\) for the curvature source
and \(-12ab\) for the literal
\((\nabla_{+\dot1}b)_A b_B-b_A(\nabla_{+\dot1}b)_B\) combination,
in units \(g^3/(4\pi)^2\) with the exterior fields and ghost stripped.
Here \(a=(p_1)_{+\dot2}\) and \(b=(p_2)_{+\dot2}\); the conversion
between the two sources is minus one quarter, since the curvature
source is \(-((\nabla_{+\dot1}\widehat f)_A\widehat f_B-
\widehat f_A(\nabla_{+\dot1}\widehat f)_B)/4\) while
\(b_A=-\widehat f_A/4\).

## Finite nonexceptional test of the marked loops

Deform the three momenta by real orthogonal shifts as in the
[finite collinear calculation](finite-collinear-outgoing.md).
The color evaluator contracts every internal index with the exact
inverse trace metric. The four marked pieces of the mixed coefficient,
before converting the source normalization, are:

| Site of the derivative | Partial derivative | Covariant connection |
| --- | ---: | ---: |
| First source slot | 12 | 12 |
| Second source slot | -12 | -12 |

Subtract the second site to form the relative derivative. Each column
is the explicit evanescent finite term: the projected pole, ordinary
finite rational residue, and scale logarithms vanish in each sum.
The null-Ward identity below concerns the original null jet, not the
deformed external fields used to integrate the marked terms.

For each site A or B and each part partial or connection, run
`OPENBLAS_NUM_THREADS=1 python replay_outgoing_su3_neutral.py A partial 1 2 4`
or use shape `1 3 8`. Run the partial cases sequentially if memory is
limited. Per-sequence records are under `out/`.
Run `python replay_outgoing_su3_neutral.py --check` to compare all 47
sequences per family and shape against the pinned SU(2) Cartan records.
Each SU(3) site-A sequence is six times the corresponding SU(2) site-A
sequence; SU(3) site B is the opposite of SU(3) site A.

## The ordinary source bracket on the null jet

Couple a source in the full dual of the antisymmetric two-adjoint
operator space and use its ordinary gauge BRST antifield term as in
the [ordinary source Slavnov check](incoming-source-slavnov-check.md).
One can work with the full space, then project with the signed source
above. Keeping the full space avoids replacing the operator by its
input bracket.

On the null Cartan jet all root curvature and root antifield factors
and their jets are zero; every elementary first variation of the
selected signed source still leaves one such zero factor. In
particular the direct bulk restoring bracket vanishes there. The
entire classical antisymmetric relative operator vanishes at rigid
degree zero, since both curvature color vectors are collinear with
\(H\). This kills the contact with the derivative of the pole functional
with respect to the source antifield. Conversely, the variation of the
dual source under the affine ordinary gauge ghost is zero, since each
root pair is weight neutral pointwise, even with variable source
profile. Together with the unchanged elementary null-jet Euler and
variation check, this extends the finite-\(\epsilon\) incoming
tree-bracket zero to this probe in the specified ordinary gauge source
extension. These zeros do not test independent rigid supersymmetry
source partners.

## The input-bracket kernel does not remove the output ambiguity

The same finite outgoing pair exchange in
[the finite matching test](finite-output-matching.md) acts nontrivially
on this signed source. The ordered color coefficients of its first
exchange are zero (the spectator curvature has color \(H\) orthogonal
to both root inputs). For the second exchange they are \(-2r^3\):
moving the first bracket through the trace pairs it with
\([H,E_{ij}]=r E_{ij}\); the other two adjoint actions introduce the
remaining factors of \(r\). The signed ordered coefficient is therefore
\(+12\). The factor \(1/2\) in the outgoing classical variation cancels
the two vector attachments; the product of two linear curvatures gives
\((-i)^2=-1\). Hence the finite exchange contributes \(-12ab\) in
curvature-source units. The replay separately tests these contractions.

A change of outgoing basis by minus four times this exchange gives
\(+48ab\) in the renormalized classical output, which is subtracted
when extracting the one-loop differential. It cancels this probe just
as it cancels the earlier SU(2) Cartan probe. This is an allowed
different convention, not a subtraction performed in the direct
projected prescription. In particular, the finite marked-loop result
and the ordinary incoming Ward zero do not fix the independent outgoing
operator matching or the complete derivative differential.
