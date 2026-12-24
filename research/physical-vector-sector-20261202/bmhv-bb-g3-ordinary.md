# \(g^3t^2\) ordinary-antifield diagrams in the BMHV \(bb\) vector row

Use the [spectator calculation](bmhv-bb-g3-spectators.md) and the
[repaired two-leg conventions](bmhv-bb-xi2-curvature-terminal.md).
The exterior legs are \(V_\mu^D,\bar\lambda^F,\theta_A=\lambda_A^{\ddagger-}\).
Define \(K=g^2 C_{\rm adj}/(4\pi)^2\),
\(G=\theta_A C^A{}_{DF}V^D_{+\dot a}\bar\lambda^{\dot a F}\).
In the tables all coefficients are for the two source markings
with the \(1/16\) normalization, in units \(igKG\).
No equation of motion is imposed.

## UV prescription and labels

As in the spectator row, use zero external momenta **only in the
logarithmic UV Taylor term**, with an auxiliary positive radial
mass-squared \(\Delta\). The difference at general nonexceptional
off-shell momenta is UV-improved and evanescent. For the momentum \(k\)
at the marked gaugino, the required finite factors, in units
\(1/(4\pi)^2\), are
\[
 \int \frac{\hat k^2}{(k^2+\Delta)^3}\ \mapsto -\frac12,\qquad
 \int \frac{\hat k^2\bar k_a\bar k_b}{(k^2+\Delta)^4}
       \ \mapsto -\frac1{12}\delta_{ab},
\]
where each integral has measure \(d^dk/(2\pi)^d\).
For the latter, the Gaussian average gives \((d-4)/24\)
times \(\Gamma(4-d/2-2)\Delta^{d/2-2}\).
The next radial terms vanish with \(\epsilon\); no zero-transfer
identity of local operators is used.

The mark \(M_1\) is \(H_f^{(1)} f^{(1)}\) with marked gaugino
momentum \(k\), and the vector end has momentum \(-k\):
\(H_f^{(1)}=2e_+\Gamma\cdot\hat k\,\lambda\),
\(f^{(1)}=-iL_\mu(k)V^\mu\).
The alternative \(M_2\) is \(H_f^{(1)}f^{(2)}\), linearized with
exterior \(V^D\); the second curvature factor is
\(g C_{XDB}L_\mu(V^D)V_{\rm int}^{B,\mu}\) if \(X\) is the
gaugino colour at the mark. A nonlinear \(H_f\) cannot supply
the exterior physical vector from its hat vector, or the
exterior gaugino from its rank-one hat matrix. An exterior vector
on \(f^{(1)}\), or exterior gaugino on \(H_f^{(1)}\), vanishes in
the UV Taylor term by its derivative.

The ordinary action vertices are:
- \(J\): the gauge gaugino current with exterior \(\bar\lambda\).
  \(U\) denotes the same current with exterior \(V\) and two
  internal gauginos. The two Wick orientations of the Majorana
  slots remove the action factor \(1/2\) in both rules.
- \(Y\): the three-vector vertex from \(g C(\partial_M V_N)V_M V_N\).
- \(R\): \(-g C_{ABI}(S^{\mu\nu}\xi)_- V_\mu^B V_\nu^I\theta_A\).
  Its two vector placements give the factor \(2\). Both vector
  indices are barred: the mixed component is a single-hat
  projection and the hat-hat component has no minus spinor entry.
- \(B\): \(g C_{ABI} c^B\lambda^I\theta_A\); \(X\):
  \(+i(\partial c')\bar\xi\gamma\lambda\), **antighost first**.
  \(Z\) is \(+g C_{BDI}(\partial_M c'^B)V_M^D c^I\), also
  antighost first. The ordered \(c\,c'\) covariance is positive.

Use the identities
\(e_+\bar\gamma(V)\lambda=iV_+\bar\lambda\),
\(\bar\xi_0\bar{\not L}(r)\lambda=-2e_+\bar{\not r}\lambda\), and
\[
 L_\mu(r)(S^{\mu\nu}\xi_0)_- e_+\bar\gamma_\nu
 =2i e_+\bar{\not r},\qquad
 \sum_{a,\mu}L_\mu(e_a)(S^{\mu a}\xi_0)_-=4i .
\]
Here \(e_a\) are four Euclidean coordinate vectors; \(e_+\) is
the chiral-component row. The last two identities use the
same \(\xi_0=(-1,0,0,0)^T\) and \(S=-i[\gamma,\gamma]/4\)
as the two-leg test.

## Rigid curvature terminal

Both dynamic ends at \(R\) must lie on the primitive cycle;
thus the exterior vector cannot be on \(R\). For \(M_1\) the
remaining ordinary cubic vertices are \(U,J\) or \(Y,J\).
There are two vector orders for \(Y,J\). For \(M_2\) only \(J\)
remains. These exhaust the primitive attachments in this family.

| Graph | Cycle | Colour product | Coefficient |
|---|---|---|---:|
| R1 | \(M_1-U-J-R-M_1\) | \(C_{BDI}C_{IHF}C_{ABH}\) | \(+1/12\) |
| R2 | \(M_1-J-R-Y-M_1\) | \(C_{BHF}C_{AIH}C_{BID}\) | \(+1/8\) |
| R3 | \(M_1-J-Y-R-M_1\) | \(C_{BHF}C_{ABI}C_{IHD}\) | \(0\) |
| R4 | \(M_2-J-R-M_2\) | \(C_{XDB}C_{ABH}C_{XHF}\) | \(-1/4\) |

The four colour ratios to \(C_{\rm adj}C_{ADF}\) are
\(+1/2,+1/2,-1/2,-1/2\), from the adjoint trace identity.
No odd Wick crossing occurs on these open fermion chains.
For R1 the scalar before colour, Clifford and radial contraction
is \(+4ig^3\): the mark contributes \(-2i\), the two fermion
covariances give \((-i)^2\), the curvature terminal gives \(-2\),
and the three ordinary insertions give \(-1\).
The hat-even slash sum on the open chain is
\(2\hat k^2(V\cdot\bar k)e_+\bar\gamma^\nu\).
Contracting with \(L_\mu(k)(S^{\mu\nu}\xi_0)_-\) gives
\(-i e_+\bar{\not V}/3\) after the radial reduction, in units
\(1/(4\pi)^2\).

For R2 and R3 the scalar is \(-4ig^3\), replacing one fermion
covariance by the \(i\) of the vector vertex. At R2 the tensor
from \(Y\), with its other two incident momenta \(+k,-k\),
leaves \((L(k)\cdot V)\bar k_x-2(V\cdot\bar k)L_x(k)\)
on the \(R\) end. Since \(L(k)\cdot V=-L(V)\cdot k\),
the angular residue is \(+L_x(V)/4\), giving
\(i e_+\bar{\not V}/2\) after the \(R\) spin factor.
For R3 the first \(Y\) tensor \(V_x k_\nu\) cancels between
its barred and hatted \(\nu\) parts: on the hatted path
\(e_+\Gamma\cdot\hat k\,\bar{\not k}\,
 \gamma_5\Gamma\cdot\hat k=-\hat k^2e_+\bar{\not k}\).
The other two tensors give, in order,
\[
 -2(V\cdot\bar k)L_\mu(k)(S^{\mu x}\xi_0)_-e_+\bar\gamma_x
   \ \mapsto\ +\frac{i}{3}e_+\bar{\not V},
 \quad
 L_\mu(k)\bar k_x(S^{\mu x}\xi_0)_-e_+\bar{\not V}
   \ \mapsto\ -\frac{i}{3}e_+\bar{\not V}.
\]
For R4 the scalar is \(+4ig^3\) (the \(M_2\) curvature
linearization has no exterior derivative \(i\)); the radial-spin
factor is \(-ie_+\bar{\not V}\). The sum of R1–R4 is \(-1/24\).

## Gauge-fixing mixing and BRST antifield terminal

In the following chains the vector leg of \(M_1\) connects
back to \(J\), directly or through \(Y\); the \(B-X\) link is the
ghost edge, possibly subdivided by \(Z\).
If \(X\) is directly next to \(M_1\) or \(M_2\) on the fermion
edge, its slash collapses the fermion propagator and leaves
a one-hat reference bilinear, zero without integration.
For \(M_1\), the exterior vector is at \(U,Y,Z\);
the exterior gaugino must be at \(J\).
For \(M_2\), the exterior vector is at the mark and \(J\)
is the sole remaining cubic vertex. The four nonzero
graphs and two additional zero chains are:

| Graph | Fermion/ghost chain | Additional vertex or closure | Colour ratio | Coefficient |
|---|---|---|---:|---:|
| X1 | \(M_1-B-X-U-J\) | vector \(J-M_1\) | \(+1/2\) | \(0\) |
| X2 | \(M_1-U-B-X-J\) | vector \(J-M_1\) | \(-1/2\) | \(-1/24\) |
| X3 | \(M_1-U-X-B-J\) | vector \(J-M_1\) | \(+1/2\) | \(0\) |
| XY | \(M_1-B-X-J\) | vector \(J-Y-M_1\) | \(-1/2\) | \(-1/16\) |
| XZ | \(M_1-B-Z-X-J\) | vector \(J-M_1\) | \(+1/2\) | \(+1/48\) |
| XF | \(M_2-B-X-J\) | vector \(J-M_2\) | \(+1/2\) | \(+1/8\) |

The colours for X1, X2, X3, XY, XZ, XF are respectively
\[
\begin{split}
 &C_{AIB}C_{IDJ}C_{JBF},\qquad C_{BDI}C_{AJI}C_{JBF},
   \qquad C_{BDI}C_{AIJ}C_{JBF},\\
 &C_{AIB}C_{BJD}C_{IJF},\qquad C_{AIB}C_{IDJ}C_{JBF},
   \qquad C_{XDB}C_{AIX}C_{IBF}.
\end{split}
\]
In these colour expressions \(J\) is a dummy colour where it
occurs as an index, not the vertex label.

For the signed slot calculation order the vertices along each
displayed chain. Wick pairing the gaugino ending at \(B\) crosses
its preceding \(c\) and gives a minus for X1, X2, XY, XZ and XF.
Their ghost propagators in the oriented slot order are \(c\,c'\)
and positive. In X3 the corresponding crossing is the \(c'\)
in \(X\) and the \(c'\,c\) propagator provides a second minus.
For XZ the ordered ghost gluon supplies \(-i\,k\cdot V\):
the \(c'\) at \(Z\) has momentum \(-k\). The expansion sign is
positive for four action vertices and negative for three.
The corrected mixing action has Fourier coefficient
\(+\bar\xi_0\not k\) when its fermion carries \(k\).

More explicitly, for X1 and X2 the scalar from mark, expansion,
three fermion covariances and the odd crossing is \(-2g^3\),
stripping colour. The \(X\) slash collapses the adjacent
fermion propagator. For X1 the remaining barred angular chain
is \(\bar\xi_0\bar{\not V}\bar{\not k}\bar{\not L}(k)\).
The angular contraction of the last two slashes has only a
chiral block, annihilating this dotted row. For X2 the first
fermion chain instead ends at the antifield; the hat-even
part reduces to \(-2\hat k^2(V\cdot\bar k)\theta\) with the
charge-conjugation inverse. The other chain is
\(\bar\xi_0\bar{\not L}(k)\lambda=-2E(k)\).
Thus the scalar and spin product is
\(-8g^3\hat k^2(V\cdot\bar k)E(k)\theta\) before the radial
integral, colour, and markings. In X3, collapsing against the
transposed mixing rule leaves
\(e_+\Gamma\cdot\hat k\,\not k\,\bar{\not V}\xi_0\).
Its hat slash term has the wrong physical chirality; its barred
slash term has a single reference hat matrix. Both vanish.

For XY, XZ, and XF the simple \(M\)-to-\(B\) spin factor is
\(-\hat k^2\theta\). For XY the scalar before this factor
is \(+2g^3\), including the \(i\) from \(Y\).
After the \(X\) slash collapse the barred current contracts the
two surviving tensors \( (L(k)\cdot V)\bar k_\nu
-2(\bar k\cdot V)L_\nu(k)\) with \(\bar\xi_0\bar\gamma^\nu\lambda\).
Their combined angular-spin factor is \(-E(V)/2\).
The hatted \(J\) index gives zero between the exterior
chiral ghost and physical gaugino. For XZ the scalar is
\(-2g^3(k\cdot V)\) before the \(M\)-to-\(B\) spin factor.
The angular residue of \((k\cdot V)\bar\xi_0\bar{\not L}(k)\lambda\)
is \(+E(V)/6\). For XF the scalar before the first spin factor
is \(-2g^3\); \(\bar\xi_0\bar{\not L}(V)\lambda=-2E(V)\)
times \(-1/2\) gives \(+E(V)\).
All these radial factors are in units \(1/(4\pi)^2\).
Using \(E(V)=iV_+\bar\lambda\) and \(2/16\) gives the table.
The mixing graphs sum to \(+1/24\), canceling the rigid
subtotal.

## Bulk and what the cancellation establishes

The direct \(t^2\) projected bulk antifield terminal is zero
by the [separate barred/hat analysis](bmhv-bb-g3-spectators.md).
The remaining primitive bulk possibilities have a linear
\(t^1\) cubic Fierz defect (three gauginos, no vector).
If \(\theta\) is on the source, a linear curvature leaves
a bridge; a nonlinear source with both vector ends internal
cannot connect to the defect with the remaining one ordinary
cubic \(g\)-vertex. If \(\theta\) is on the ordinary BRST
terminal, the required mixing and Fierz vertex leave at most
one ordinary cubic vertex. Only a three-vector vertex could
receive both barred source vectors, but then that source-vector
cycle is disconnected from the fermion/ghost vertices.
If \(\theta\) is on the ordinary rigid vertex, the only
remaining ordinary cubic capable of coupling to the Fierz
gauginos is the gauge current. The Fierz defect must emit the
exterior gaugino and send both its internal fermions to that
same current, producing a separate fermion bubble or a bridge,
not a primitive cycle including the source. A quadratic
rigid antifield terminal with an exterior antifield has only
one dynamic end. An exterior physical \(V\) on a source
curvature cannot replace a missing internal end in these cases.

Consequently the primitive cubic-order three-leg sum in this
projection is exactly the source-antifield value,
\[
 \boxed{-\frac58\,igKG+\left(-\frac1{24}+\frac1{24}\right)igKG
        =-\frac58\,igKG.}
\]
The fixed particular bulk restorers have zero direct
antibracket with this source, as in the two-leg check. This
is a diagrammatic cancellation at \(g^3t^2\) in the specified
\(V,\bar\lambda,\theta\) projection, not a calculation of the
other antifield, antighost, or higher rigid-degree rows.
The [exact replay](replay-bmhv-bb-g3-ordinary.py) checks the
signed slot crossings, two colour examples, the reduced
Clifford contractions, and the rational cancellation.

Together with the [two-leg result](bmhv-bb-xi2-curvature-terminal.md),
the whole calculated \(\theta,\bar\lambda\) family in this
projection is \(iK((5A-2B)/12-5gG/8)\), with
\(A=(\partial_{+\dot a}\theta)\bar\lambda^{\dot a}\) and
\(B=\theta\partial_{+\dot a}\bar\lambda^{\dot a}\).
There is no \(g^4\) primitive with two external vectors in this
family: after stripping \(t^2\), a local insertion has dimension
five, while \(\theta,\bar\lambda,V,V\) already have dimension six.
This power count does not exclude \(g^4\) in different BV rows.
