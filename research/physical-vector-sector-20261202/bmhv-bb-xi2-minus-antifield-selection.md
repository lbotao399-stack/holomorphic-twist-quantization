# Which gaugino antifield carries the rigid-degree-two BMHV bulk breaking?

This note distinguishes the minus antifield in \(bb\) from the
antifield affected by the bulk restoring term. Use the same
fixed chiral rigid spinor \(\xi=t\xi_0\) as in the Stage 25
engine, with \(\xi_0=(-1,0,0,0)^{\mathsf T}\) in the
\((\lambda_+,\lambda_-,\bar\lambda_{\dot1},\bar\lambda_{\dot2})\)
order. In this convention the \(\lambda^{\ddagger-}\) component
is the *second* component of the exterior gaugino antifield.
The bulk counterterm proportional to
\(((\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha})^2\)
instead uses the **plus** component.

## Direct minus-row selection at the \(d\)-dimensional vertex

The gaugino-antifield part of the
[bulk master-equation defect](../../article_current/sec2_primer.tex)
contains the term \((\slashed{\nabla}\gamma^N\xi)_\alpha
(\bar\xi\gamma_N\lambda)\), two terms proportional to
\(\xi_\alpha\) or \((\gamma_5\xi)_\alpha\), and the translation
bilinear \(\bar\xi\gamma^N\xi\). On the fixed chiral ray the
translation bilinear vanishes for barred and hatted \(N\):
a barred gamma flips chirality, while the hatted spin factor
leaves the antisymmetric same-chirality charge pairing.
The two terms proportional to the rigid spinor vanish on the
minus row.

For the first term, if precisely one of the two gamma indices
in \(\slashed{\nabla}\gamma^N\xi\) is hatted, the four-dimensional
factor flips chirality and its minus row is zero. If both are
hatted, their four-dimensional factor is the identity on \(\xi\)
and that row is also zero. If both are barred, the strict
four-dimensional Fierz contraction gives zero on this row by
itself. The independent finite-matrix calculation verifies
each of those barred free-momentum coefficients, not a sum
taking \(d\to4\) after a UV pole. Consequently the minus row of
the projected rigid-degree-two defect vertex vanishes before
the graph integration. This argument does not change a
convention for the sign of the hatted Clifford square and
does not infer the coefficient on the plus row.

## The other way to make a minus exterior antifield

The rigid-degree-one three-gaugino defect can combine with the
rigid-degree-one ghost–gaugino quadratic mixing in the shifted
action. Then the exterior antifield sits on the ordinary
gaugino-antifield–ghost vertex. This route is separate from the
direct vanishing of the minus row at the defect vertex.

For the two-field shape at \(g^2t^2\) the candidate ring
contains the defect, the ghost–gaugino mixing and the
gaugino-antifield–ghost vertex. For the three-field shape at
\(g^3t^2\), the extra exterior vector is emitted from a
gaugino–vector or ghost–vector cubic vertex. All cyclic
placements are included. The alternative rigid curvature
vertex with an exterior antifield has two **vector** ring
ends, whereas the defect carries the sole exterior gaugino
and has two **gaugino** ends. The remaining ordinary vertices
with only vector exteriors cannot convert one species into
the other. Linear rigid antifield vertices have too few
ring ends. Antifields themselves are external in this polarization.

Perform the literal Stage 25 Majorana contractions and compute
the finite polynomials twice, by the Taylor-first and
shifted-simplex UV integrals. They agree graph by graph. For
the minus row both the \(g^2\) and \(g^3\) arrays are empty
after the corresponding Wick contractions, with no ordinary
pole. The plus row gives 8 and 24 nonzero records before
summing, respectively. Those plus-row records are a control
on the diagram generator, not the complete plus-row bulk
defect; that row must also include the nonzero direct
rigid-degree-two vertex. In the portable receipt row indices
are zero based: 0 is plus and 1 is minus.

Thus the two EOM-shaped core coefficients called \(A,B\) in
the [relative bridge sign test](bmhv-bb-xi2-relative-bridge-sign.md)
are both zero for the **minus** exterior antifield in these
pure \(\mathcal N=1\) SYM packets. The algebraic \(B-A\)
test is still valid for a nonzero core; the physically
relevant next test uses the plus row with its corresponding
spinor covariant derivative. This is not a statement that
the primitive marked \(bb\) graph with an exterior
\(\lambda^{\ddagger-}\) vanishes, since that graph contains
the composite insertion rather than the integrated bulk core.

```sh
dir=research/physical-vector-sector-20261202
OPENBLAS_NUM_THREADS=1 python "$dir/replay-bmhv-xi2-minus-antifield.py" stage25
```
