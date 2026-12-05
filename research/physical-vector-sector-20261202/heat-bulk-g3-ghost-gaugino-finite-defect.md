# First finite three-field bulk QME component in the physical heat scheme

In pure SYM and the standard unsplit heat gauge, take the exterior
packet \(c(p_1),\lambda_-(p_2),\bar\lambda_{\dot2}(p_3)\), with matrix
colors \(E_{01},E_{10},E_{00}\) and \(p_3=-p_1-p_2\). The ghost \(c\) uses
the historical heat sign. Let \(d_i=i(p_i)_0-(p_i)_3\). This is a bulk
QME defect packet, not a \(bb\) insertion and not an outgoing heat/BMHV
matching amplitude.

The direct finite marked coefficients in \(g^3/(4\pi)^2\) units are:

| Marked loop line | Finite coefficient |
|---|---:|
| \(q\) | \(-4d_2\log(3/2)\) |
| \(q-p_1\) | \(4(d_1+d_2)\log(3/2)\) |
| \(q-p_1-p_2\) | \(4d_1\log(3/2)\) |
| Sum | \(8d_1\log(3/2)\) |

Each power coefficient vanishes. The three cubic gauge-fixed BV
vertices are built with both mode orientations before filtering the
exterior component. There are two internal color routings. The marked
ring has one additional \(-S\) insertion relative to the BV bracket
and two ordinary propagator signs in the Stage 31 convention. A
cubic/quartic bubble in this exterior sector is zero: the quartic
vertex needs two exterior vectors, whereas the packet contains none.
There is no one-vertex quintic tadpole. The lower finite bulk primitive
is entirely vector bilinear, so its nonlinear variation with the
classical cubic vertex cannot produce \(c\lambda\bar\lambda\).

The replay recomputes the Wick products with both the fused and
sequential contractions. An independently contracted reversed ring
and a direct shifted-Gaussian integration give 21 additional exact
comparisons, counting raw, finite, and power outputs. Run
`bulk_cubic_ghost_gaugino_defect.py` with and without `--reverse`,
then `check_bulk_ghost_gaugino_defect.py`.

## What this fixes in a local finite primitive

Use the three classical cubic tensors for the vector–gluino
current, the left-antifield ghost action and the right-antifield
ghost action, with respective relative coefficients \(a_0,a_1,a_2\).
Taking their free BV variations on this packet gives, with \(g\)
removed, \(-d_1,d_1+d_2,-d_2\), respectively. Comparison with the
computed defect gives
\[
a_1=a_2,\qquad a_0=a_2-8\log(3/2).
\]
The first relation comes from cancellation at \(d_2\); the second
uses the nonzero \(d_1\) coefficient. The inherited nonlinear
variation of the lower vector primitive is zero in this component.
Run `fit_bulk_ghost_gaugino_defect.py` to replay these statements.

The free coefficient \(a_2\) is not determined by this packet. One homogeneous direction is a [common finite coupling change](heat-bulk-g3-finite-coupling-direction.md), which no additional Ward packet can fix.
For instance, choosing it zero solves the projected primitive
equation, but this choice has not been checked in the adjacent BV
or rigid-supersymmetry channels. The result does not yet fix the
finite cubic bulk contact with the quadratic \(bb\) source.
