# Direct BMHV four-vector incoming pole of the \(bb\) source

This is the ordinary, amputated, one-loop 1PI **incoming insertion**
in pure \(\mathcal N=1\) SYM, not the marked \(s_1(bb)\) amplitude.
In the normalization of [the projected BMHV calculation](bmhv-bb-full-renormalized.md),
its quartic pole is
\[
 \left.(bb)_{1,\mathrm{bare}}\right|_{V^4,\mathrm{pole}}
 =-\frac{2 g^2 C_{\mathrm{adj}}}{(4\pi)^2\epsilon}
   \frac{\kappa^{AB}f^{(2)}_{++,A}f^{(2)}_{++,B}}{16},
 \qquad d=4-2\epsilon .
\]
Here \(f^{(2)}_{++}=g[V_{+\dot 1},V_{+\dot 2}]\) is the quadratic
part of the curvature, so this is order \(g^4\). At this order the
pole is constant in four independent external momenta. The result
tests, rather than uses, the previously derived source Ward prediction
of a bare pole/tree ratio \(-2C_{\mathrm{adj}}\).

## Diagram selection and integration

The starting vertices are the \(2\)-, \(3\)- and \(4\)-vector parts
of \(bb\), with \(b=-(f_{++}+2it\lambda^{\ddagger-})/4\).
Only the curvature terms contribute to this ordinary pole: the
gaugino antifield does not contract and cannot be an exterior vector.
The two loop legs at the insertion are vectors. An ordinary
ghost-vector or gaugino-vector cubic vertex, with a vector external
leg, has two non-vector loop legs. A mixed transition would need
an external ghost or gaugino, absent here. Thus every 1PI graph
in this sector is a vector ring. Aside from the operator,
the complete cyclic bulk sequences are:

| Source | Ordered ordinary bulk vertices |
| --- | --- |
| Four vectors | One quartic or two cubic |
| Three vectors | One cubic and one quartic, in both orders, or three cubic |
| Two vectors | Two quartic, one quartic and two cubic in all placements, or four cubic |

The Wick enumerator contracts every allowed source/bulk slot and
divides by two for the two loop orientations. Terms with hatted
indices have no hatted exterior polarization and have at least one
closed hatted index sum; they can affect finite amplitudes but not
the simple ordinary pole in this lane. The linear source derivatives
and cubic Yang–Mills vertices determine a numerator of total loop
momentum degree \(2j\), where the ring has \(j+2\) denominators.
To extract the zero-external-degree UV residue without a scaleless
integral, give the denominator a common infrared mass \(m>0\).
The radial integral is
\[
 \int\frac{d^dk}{(2\pi)^d}\frac{(k^2)^j}{(k^2+m^2)^{j+2}}
 =
 (4\pi)^{-d/2}(m^2)^{-\epsilon}
 \frac{\Gamma(j+d/2)\Gamma(\epsilon)}{\Gamma(d/2)\Gamma(j+2)}.
\]
The prefactor of \(1/[(4\pi)^2\epsilon]\) is one for every \(j\).
The remaining angular monomial of even individual exponents \(a_\mu\)
has average \(\prod_\mu(a_\mu-1)!!/\prod_{\ell=0}^{j-1}(4+2\ell)\);
an odd exponent kills it. Since \(j\leq3\), multiplying by 192
makes all angular sums integral. The residue does not depend on
\(m\), and no statement about a finite zero-momentum amplitude is made.

## Replay

Use the repository's Stage 25 model and run from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python research/physical-vector-sector-20261202/reintegrate-bmhv-bb-quartic-pole.py stage25 /tmp/bb-pole.json
node research/physical-vector-sector-20261202/check-bmhv-bb-quartic-pole.js /tmp/bb-pole.json research/physical-vector-sector-20261202/replay-bmhv-bb-stage36-exact.js
```

The graph amplitudes are stored as integer polarization coefficients
in units \(1/393216\); the generators in the exact verifier give
\(C_{\mathrm{adj}}=4N\) for \(SU(N)\) in its real structure-constant
normalization. The verifier uses a separately expanded curvature tree;
it compares the full polarized polynomial, not a single component or
a least-squares ratio. The four-field BV poles with exterior antifields,
the finite evanescent Ward insertion, and bridged graphs are separate.

## Verified result

The exact \(SU(2)\) test compares 108 nonzero color/polarization
coefficients from 174 nonzero ordered attachment records and
recovers the ratio \(-16\). A second generation pass using
the standalone runner reproduced the same raw file byte for byte:
SHA-256 \`1be940be033b1868dd57d888c55b0040614ea36cb9778c6a0c9f048c5818467a\`.
All 32,304 distinct uncontracted color signatures reduce, after
the metric identifications, to connected trivalent one-cycle graphs
with four labeled exterior leaves. Following each attached tree
as a nested adjoint commutator therefore places every color
coefficient in the span of adjoint trace words of length four.
This is the trace space used in the earlier [fields-only check](bmhv-bb-full-renormalized.md).
Its three inequivalent words are already independent on \(SU(2)\);
the curvature tree multiplied by \(C_{\rm adj}\) is in the same
span by commuting the two adjacent pairs inside the trace. Thus
the \(SU(2)\) check does not omit a color tensor that first becomes
visible at larger rank.

The [figure](bmhv-bb-quartic-source-pole.svg) gives the six nonzero
topology contributions for a fixed nonzero \(SU(2)\) component.
The seventh topology, the two-quartic triangle, gives zero in the
ordinary residue. These numbers neither assign the finite part
nor include the marked evanescent vertices of \(s_1\).
