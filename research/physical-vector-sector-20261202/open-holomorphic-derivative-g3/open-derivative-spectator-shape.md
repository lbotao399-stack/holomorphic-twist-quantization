# Spectator-momentum cancellation in the barred higher-propagator source terms

Keep the first open-color SU(3) probe of the [barred Ward
assembly](open-derivative-barred-ward-assembly.md). The colored inputs
are \(T_3,T_8\), with a barred gluino of color \(T_2\), two vectors of
colors \(T_1,T_8\), and the first vector longitudinal. Only the first
dotted component of the gluino is selected. In Cartesian Euclidean
coordinates take
\[
 q=(1,0,2,0),\qquad p_1=(0,1,0,2),\qquad
 V^{(2)}=(1,0,0,1),\qquad p_2(s)=(1+s,-1,1,s).
\]
Thus the spectator linear curvature is constant and the local
three-field jets have degree at most two in \(s\).

The independently replayed ordinary barred triangle and box sums,
with outgoing terms subtracted, are the following. The two finite
columns are the sector integral and an independent smoothed Duffy
integral at \(\mu^2=1\). Values have the source normalization of the
preceding probe.

| s | Euclidean Gram determinant | Exact higher-propagator source pole | Sector finite part | Duffy finite part |
|---:|---:|---:|---:|---:|
| -1 | 10 | 3 + 27i/4 | -12.905421472 + 10.699240476i | -12.905421477 + 10.699240478i |
| 0 | 25 | 3/2 + 33i/4 | -8.323356328 + 8.003487884i | -8.323356330 + 8.003487888i |
| 1 | 90 | 39i/4 | -3.741291184 + 5.307735291i | -3.741291183 + 5.307735298i |
| 2 | 205 | -3/2 + 45i/4 | 0.840773960 + 2.611982699i | 0.840773964 + 2.611982709i |

All nonempty external subset sums are nonzero. The 26 nonzero rows
at each sample include the unexpanded terms of the repeated-route
gauge boxes. Both the second and third differences of the higher
source sum vanish to roundoff in both integrations. The scale-shift
test at \(\mu^2=2\) agrees with the exact higher-propagator pole.

## Explanation before integration

In the exact reconstructed rows, every denominator routing coefficient
of \(p_2\) is zero. The surviving spectator leg sits at the source,
not at an ordinary vertex on the loop. Thus the loop propagators
depend only on \(q,p_1\) along this deformation. Every Gaussian-rational
coefficient of each raw Cartesian loop numerator is affine in \(s\).
This is not inferred from the finite numerical differences: for every
ordered interaction shard and route/placement label, the replay checks
the coefficient polynomials at more nodes than their degree bound.
That bound counts every vertex momentum slot and one possible numerator
momentum per propagator. Thus no additional nonzero numerator row,
including on a spectator-dependent denominator, is hidden between the
sampled points. The check is on the exact rational reconstruction
from the pinned Wick engine.

The known ordinary bubble sum is also affine: its only noncanceling
logarithms are at the fixed scales \(q^2=5\) and \((q+p_1)^2=10\);
the spectator holomorphic momentum component enters only linearly.
The separately tabulated hatted and marked terms are local in the
jets. In particular, the third difference of the **source side**
vanishes on this deformation, before evaluating any finite bulk form
factor. This direction therefore does not test the nonlocal bulk
functions of \(q\) and \(p_1\). Deforming either of those momenta is
needed for a nontrivial shape check of the bulk Ward completion; the
source result here is not a full finite Ward identity.

Run from the Stage 36 work directory after generating the ordinary
pole tables:
```sh
python check-open-derivative-spectator-shape.py out out/open-relative-spectator-shape
```
