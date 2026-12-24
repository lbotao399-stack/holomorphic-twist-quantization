# Projected auxiliary-antifield row with two chiral gauginos

In the [same BMHV representative](bmhv-bb-bosonic-antifields.md), take
\(O_b=\kappa^{AB}\widehat f_A\widehat f_B/16\),
\(\widehat f=\bar f_{++}+2it\lambda^{\ddagger-}\), and \(\xi=t\xi_0\).
The action and \(\Delta_0=\{S_d,S_d\}_d/2\) are pinned to
[the main-tree action](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec2_primer.tex).
This note computes the primitive one-loop insertion with exterior
\(D^\ddagger,\lambda_+,\lambda_+\) at \(g^3t^2\). All exterior spinors
have the common hat reference spinor used by the source and \(\xi_0\).
The source has dimension four; after stripping \(t^2\) this row has
dimension five with no derivatives. All its primitive amplitudes are
zero **before integration**, including both allowed bulk-defect
families. The proof holds at generic physical off-shell momenta
and makes no subtraction of a purported \(s_0\)-exact term.

## Vertices and admissible cycles

Write \(M=(s_d-s_0)\widehat f\,\bar f_{++}^{(1)}\) for the
linear marked source (\(\bar f^{(1)}\) is the derivative part of
the barred curvature), \(S=(\bar f_{++}^{(1)})^2\) for the
linear-linear unvaried source, \(J\) for the ordinary gauge–gaugino
current \(g\bar\lambda\gamma^M V_M\lambda\) with one exterior
gaugino, and \(U\) for the rigid \(tg D^\ddagger V_M
\bar\xi_0\gamma_5\gamma^M\lambda\) vertex with exterior \(D^\ddagger\).
These labels indicate vertex content, not suppressed relative signs
in nonzero amplitudes. Here each amplitude has zero numerator.

The linear part of \(U\) has one dynamical end and is a bridge.
The \(g cD D^\ddagger\) vertex cannot route its internal \(D\) through
a primitive cycle in these families; at the available rigid degree
the only other \(D\)-ending vertex has exactly one dynamical end.
An exterior \(D^\ddagger\) from directly varying the antifield
completion of the source is excluded by the same wrong-chirality
or rank-one hat projector as in the [bosonic row](bmhv-bb-bosonic-antifields.md).
A nonlinear marked source with more than two internal ends would
need an exterior leg: there is no exterior vector, and taking the
marked gaugino exterior kills the hat derivative or the rank-one
connection coupling. An unvaried \(\lambda^{\ddagger-}\) source
cannot enter. Keeping both exterior gauginos at one ordinary
current gives only one dynamical end and is not a primitive cycle.

Consequently the marked cycles have vertices \(M,J,J,U\), with both
\(J\)'s on the vector-starting path of \(M\), both on the
gaugino-starting path, or one on each. For the bulk contribution
there are two distinct cycles:
- \(S,J,\Delta_0^{(2)}|_{D^\ddagger},J\), with both \(J\) exterior
  gauginos and the actual last term of the pinned \(\Delta_0\).
- \(S,J,\Delta_0^{(1)}|_{\lambda^3},U\), with one exterior gaugino
  at \(J\) and one at the cubic bulk defect. In particular, the
  cubic defect cannot be omitted just because it is degree one in
  the rigid ghost: \(U\) supplies the second power.

No vanishing of tree dressings or generic finite redefinitions
is asserted by the primitive cycle census.

## Evaluation

Barred gamma matrices flip physical chirality and hatted gamma
matrices preserve it. The Majorana transpose reverses a chain but
does not change this counting or its hat rank. In the projected
row all external gauginos, the ghost, and the marked spin projector
use the same chirality. The common-reference bilinear of one
hat generator is zero. Put \(K=\Gamma\cdot\hat k\). Every fermion
line uses \(K\) up to orientation because all external momenta
are barred, and \(KK=\hat k^2\).

**Marked boxes.** The gaugino leg of \(M\) meets \(J\) or \(U\)
directly. On that one-edge path the mark contributes \(K\).
If the gamma at the other end is barred, the slash on the edge
must be barred and the hat word is \(K\). If the gamma at the
other end is \(\Gamma^m\), the slash must be hatted and the word is
\(KK\Gamma^m\) or its reversal. In either case the path projects to
zero independently of the other path or of the exterior ordering.

**Bulk quadratic-ghost box.** The terminal is
\[
 -ig t^2 C^A{}_{BC}D^\ddagger_A
 (\bar\xi_0\gamma_5\gamma^M\lambda^C)
 (\bar\xi_0\gamma_M\lambda^B).
\]
In its barred term \(\bar\xi_0\gamma_5\) is a scalar multiple of
\(\bar\xi_0\). The contraction of the two same-ghost vector
bilinears is zero: the four-dimensional vector metric in mixed
spinor indices is proportional to
\(\varepsilon_{\alpha\beta}\varepsilon_{\dot\alpha\dot\beta}\),
and \(\varepsilon_{\alpha\beta}\xi_0^\alpha\xi_0^\beta=0\).
This holds for arbitrary internal gauginos. In the hatted term
each \(J\) is barred because its vector flows directly to \(S\).
On each one-edge fermion path the slash must be barred to go
between the two equal-chirality endpoints. Each path thus has
only the one hat matrix at the bulk terminal, and is zero.

**Bulk linear-ghost box.** The terminal is
\[
 -\tfrac{ig t}{2}C_{ABC}
  (\bar\lambda^A\gamma^M\lambda^C)(\bar\xi_0\gamma_M\lambda^B).
\]
If its exterior gaugino is in the ghost bilinear, that bilinear is
zero: barred by chirality, hatted by the rank-one projection.
If the exterior gaugino belongs to the ordinary current factor,
the gamma at each of the two bulk fermion ends is of the same
type (barred or hatted), with their vector indices contracted.
The other endpoint of either fermion edge has a barred gamma,
from \(J\) or \(U\), since both vectors flow directly to \(S\).
For barred bulk index the fermion slash is hatted; for hatted
bulk index it is barred. Both choices leave exactly one hat
matrix on each path. This treats either Wick placement in the
ordinary current factor without identifying their Grassmann signs.

Thus none of these diagrams has either a \(1/\epsilon\) pole or a
finite contribution in this projection. The argument does not
use axial \(R\) invariance or the gaugino field equation. It does
not claim the full off-shell \(s_1(bb)\).
