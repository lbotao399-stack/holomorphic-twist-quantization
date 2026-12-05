# Highest-coupling pure-field BMHV bulk defect and its restored vector bridge

This is the order-\(g^4\), rigid-degree-one bulk calculation in
the pinned untwisted Majorana BMHV Feynman gauge, not a new
primitive marked \(bb\) amplitude. In the Euclidean \(e^S\)
engine convention write \(R_\mu=i\xi^{\mathsf T}C_4\bar\gamma_\mu\lambda\)
and \(S_V=\int\kappa(F_{\mu\nu},F_{\mu\nu})/4\).
For one exterior gaugino and three ordinary barred exterior
vectors the direct finite bulk core is
\[
 \frac{2g^2 C_{\mathrm{adj}}}{3(4\pi)^2}\,
                 \delta_R[S_V]_{\rm quartic}.
\]
Here \(\delta_R\) replaces a single vector by \(R\) at every
position, and \([S_V]_{\rm quartic}\) includes two powers of \(g\).
The pure-\(F^2\) restoring bulk term in this weight gives the
opposite polynomial. The calculation is done with unrestricted
four-dimensional external vector and Majorana polarizations.

## Actual box and direct tensor check

The insertion is the cubic three-gaugino part of
\(\frac12\{S_d,S_d\}_d\); the other three vertices are ordinary
gaugino–vector vertices. Each of the six vector orders around
the loop has one surviving finite record, with the hatted
defect vertex and three barred ordinary vertices. The Taylor
degree is zero. Both the usual momentum Taylor expansion and
combining the denominators first retain the logarithmic
rank-four angular term; no external momentum or equation of
motion enters its coefficient. The Clifford factors explicit
in the graph produce a finite term from \(d-4=-2\epsilon\)
multiplying the simple pole. The two graph implementations of
the radial extraction agree coefficient by coefficient.

For the independent restoring tree check start directly from
\[
 [S_V]_{\rm quartic} =
 \tfrac{g^2}{4}\int F_{XAB}F_{XCD}
          V_\mu^A V_\nu^B V_\mu^C V_\nu^D .
\]
In this formula only, \(F_{XAB}\) denotes the invariant
structure constants, not the space-time curvature. Inserting
\(R\) and three arbitrary test vectors in every slot produces
24 terms. No value from the quartic Ward equation is fed into
the loop. The displayed \(+2/3\) is tested at full Cartesian
polynomial level, with the sign of the restoring tree fixed
by the earlier bilinear variation in this same convention.

Every loop color graph is a connected four-cycle of adjoint
structure constants. After cyclicity and reversal the space
has at most three universal trace words. It also contains the
tree tensor after multiplication by \(C_{\mathrm{adj}}\):
expand \(\mathrm{tr}_{\mathrm{adj}}([T_A,T_B][T_C,T_D])\)
into four-letter words. The three trace words are linearly
independent on the exact \(SU(2)\) probes
\((1,1,2,2),(1,2,1,2),(1,2,2,1)\) (determinant of magnitude
two). Evaluating all 81 \(SU(2)\) color choices, including 18
nonzero ones, is therefore faithful in this universal space;
there is no residual color tensor missed by a single-group fit.
The result applies factorwise to semisimple groups.

## Three-gaugino control and effect of sewing

The only other pure-field three-leg shape at this rigid degree
has three exterior gauginos. Computing the defect triangle
with a vector exchanged between two ordinary bulk vertices
gives nonzero individual records, but their color-weighted
sum is zero. The three-leg color word reduces to the
antisymmetric structure constant; together with fermion
statistics it leaves a symmetric cubic spinor tensor.
Its Spin(4) decomposition contains no spinor that can pair
with the rigid source \(\xi\), consistently with the exact
cancellation. Auxiliary fields have no ordinary interactions
in this pure-field bulk sector.

With the previously computed [bilinear](bmhv-bb-g2-restored-vector-bridge.md)
and [cubic](bmhv-bb-g3-restored-vector-bridge.md) cores, this
directly checks the pure-field bulk restoration at rigid
degree one through its allowed coupling powers.
Sewing either core to the same barred vector leg of \(bb\)
preserves the cancellation. The one chosen for replay here
has a nonzero numerator remainder modulo its bridge momentum
squared before adding the restoring term; its vanishing is
not an artifact of restricting to a local sample or setting
the source transfer to zero. The bulk and source moments are
not forced to share a zero-total-momentum constraint.

This does not cover rigid-degree-two antifield diagrams,
ordinary ghost completions, or independent finite source
subtraction. Those are separate from the pure-field bulk
restoration and from the previously replayed primitive
marked source loops.

```sh
dir=research/physical-vector-sector-20261202
OPENBLAS_NUM_THREADS=1 python "$dir/replay-bmhv-bb-g4-bulk-bridge.py" stage25
```
