# Ordinary incoming relative-derivative vector pentagons at g⁴

This is the linear two-curvature incoming vertex with the
ordinary rigid replacement of the first exterior vector by
the dotted gluino. It is one family in the ordinary Ward
combination for the relative derivative; it is not a marked
graph and is not the renormalized differential. The remaining
ordinary gluino, antifield and ghost families, nonlinear
source rows, output partners, bulk terms and counterterms
are outside this calculation.

Use the open SU(2) probe of the [primitive marked
calculation](open-derivative-g4-complete-primitive-marked.md).
The source in the signed curvature normalization starts at
two linear barred curvatures. A pentagon at g⁴ therefore has
four ordinary cubic vertices. With only exterior vectors
before the rigid replacement, a gluino or ghost line cannot
connect those ordinary vertices to the all-vector source.
Both internal orientations and both differentiated placements
are included. At each ordered attachment the independent
matrix-chain calculation takes the product of four
three-vector tensors between two linear curvature vectors.
With loop variable `l` at the first internal line and
total exterior momentum `P`, the relative derivative
multiplies by its directional derivative symbol applied to
`−2l−P`. The weight is half the difference of the ordered
adjoint color chains with the two source colors exchanged.
The vector on the first exterior ordinary vertex is obtained
by the rigid spinor-to-vector projection of its dotted
gluino. No marked residue is used as input.

There are twelve nonzero ordered route polynomials in the
barred chain, totaling 3,850 nonzero monomial coefficients.
The ordinary barred pole is `−3/2 + 5i/6`, and the
explicit hatted numerator gives the separate finite term
`11/80 − 23i/240`, in units `g⁴/(4 pi)²) before
the literal two-b factor of `−1/4`. These numbers do not
include the finite barred integrals.

At every pentagon the numerator rank is at most seven, and
rank six gives the logarithm. Thus the Taylor method uses the
rank-six numerator and the first denominator expansion times
rank seven. The denominator-first computation instead shifts
only the rank-seven numerator to rank six. Its shift averages
to the exact centroid of the five Feynman parameters. The
two expressions agree per route, separately for barred and
hatted contributions. In the vector-only chain the barred
endpoints force every hat run to terminate in hatted loop
momenta, with no independent hatted trace. A fifth formal
axis therefore records the power of `hat l²` before angular
averaging; it is not substitution of an actual extra dimension.
The first-order expansion of the hat moment with positive
power h is the coefficient `−(h−1)!` after stripping epsilon.
A direct check compares the symmetrized cubic tensor with the
unsymmetrized BMHV action at 200 index/shift assignments.

The first output can be replayed with
`python replay-open-derivative-g4-ordinary-vector-pentagons.py 4 /tmp/pentagons.json --chain-only --pole-only --with-hats`.
Omit `--chain-only` to compute barred numerators by the direct
Wick-slot walk as well. The lower-coupling check at order 3
uses the earlier g³ open-color probe.
