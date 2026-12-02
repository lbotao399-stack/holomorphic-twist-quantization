# Mixed gauge–rigid Slavnov–Taylor projector for the curvature antifield

Use the common pure semisimple SYM standard gauge with the auxiliary \(D\) and multiplier \(B'\) retained and a single chiral commuting rigid ghost. The following is a **local projection of the source-free identity**, independent of the scalar insertion. It neither assumes that the ordinary graphs already obey the identity nor determines the two-rigid-ghost translation normalization.

On a simple factor write the gauge part of the vector variation as \(a\,\partial_\mu\omega+g b[V_\mu,\omega]\), using a commutator convention consistent with the chosen sign of \(g\) and vector action. Write the physical spin-two-form part of the rigid gaugino variation as its common tree spin factor contracted with
\[
 u(\partial_\mu V_\nu-\partial_\nu V_\mu)+g v[V_\mu,V_\nu].
\]
An overall common sign of each full variation plays no role. All four coefficients have tree value \(1\); \(\delta a,\delta b,\delta u,\delta v\) below denote their first-order shifts after factoring \(t=\hbar g^2 C_A/(4\pi)^2\).

## Noncommuting jet

At a point choose
\[
 \omega=0,\quad \partial_1\omega=X,\quad V_2=Y,\quad [X,Y]\ne0,
 \qquad \partial_i V_j=0,\quad \partial_i\partial_j\omega=0 .
\]
Set other vector components and other first derivatives of \(\omega\) to zero. Extract only the \([X,Y]\) term in the \(12\) spin-two-form coefficient. The gauge variation of \(\partial_1V_2-\partial_2V_1\) gives \(gb[Y,X]\). That of \(g[V_1,V_2]\) is \(ga[X,Y]\); terms containing an undifferentiated \(\omega\) vanish. The adjoint action on the rigid gaugino result also vanishes at this point. Consequently, the projected ST identity is
\[
 av=bu,\qquad
 \delta v-\delta u-\delta b+\delta a=0 .
\]
A possible local term with two antifields needs a separate check before imposing closure on fields. The mixed \(\theta D^\ddagger\,\xi\omega\) structure (\(\theta=\Lambda^\ddagger\)) multiplies the \(D\) equation of motion in the projected relation. The analogous multiplier term multiplies the multiplier equation. Both vanish at \(D=B'=0,\ \partial\cdot V=0\) for this specified exterior jet. The choice of nonoverlapping \(\partial_1\omega\) and \(V_2\) also prevents an independent longitudinal gaugino term from contributing to the projection. A local mixed gauge–rigid correction to the gauge-ghost transformation itself with one \(\xi\) and one \(\omega\) would need a physical coefficient of dimension \(1/2\) in the massless renormalizable pure theory; none exists. None of these simplifications eliminates \(D\) elsewhere from the BV complex.

## Ordinary entries already available and missing datum

For raw heat-minus-BMHV at fixed tree coordinates, the [linear BRST calculation](linear-brst-finite-restoration.md) in standard gauge gives \(\delta a=K\), \(K=\gamma_E+1+\log 2\). The [ordinary transverse one-rigid-ghost calculation](rigid-transverse-ward-b0-correction.md) gives \(\delta u=K\) **before** its finite restoring term. The [independently computed nonlinear bulk contact](nonlinear-scalar-two-vector-raw-sewing.md) gives
\[
 \delta v=\tfrac32(H_2-H_3)=-\tfrac32\log(3/2).
\]
For this identification, the classical cubic curvature bracket on the two labeled vectors is \(ig f_{bce}\bar\xi[B,E]\Lambda^e/2\), and \(C_A f_{bce}/2=\operatorname{tr}_{\rm ad}(T^b T^c T^e)\), so the stripped one-loop coefficient in the contact calculation is precisely this relative \(\delta v\). The two barred source indices give no additional conversion in this bulk term. The projected raw mixed residual is therefore
\[
 -\tfrac32\log(3/2)-\delta b.
\]
Computing the \(V^\ddagger Vc\) ordinary action vertex in the same gauge supplies the remaining independent \(\delta b\). Its value cannot be read off from this equation by declaring the raw finite comparison restored. If the prior quadratic restoration is applied first, adding \(11/24\) to \(\delta u\) further subtracts \(11/24\) from this residual, unless a change in the other vertex is simultaneously made and accounted for.

After both the coupling and gauge transformation have been independently matched so that \(\delta a=\delta b\), and after the chosen one-chiral-ghost normalization sets \(\delta u=0\), a restored comparison must have \(\delta v=0\) in that convention. This is a test on the resulting finite nonlinear contact, not a substitution for computing it.

There is a companion derivative-of-gauge-parameter test on the physical three-point vertex: if \(Z\) is the relative gaugino kinetic coefficient, \(w\) the \(V\Lambda\Lambda\) action coefficient and \(e\) the adjoint gauge action on \(\Lambda\), the \(\partial_\mu\omega\) terms cancel when \(aw=eZ\). Thus the corresponding local test is \(\delta w-\delta Z=\delta e-\delta a\) after restoration. The dimensions in the pure physical action allow no higher-derivative correction in this projection. This identifies a second independent check, not the complete nonlinear ST solution.

[The remaining ordinary vector BRST vertex is computed here](vector-brst-cubic-common-gauge.md): at canonical standard gauge the terminal vector and auxiliary graphs pair to zero in the local zeroth jet, so the projected raw residual is now fixed.

[The independent pure gauge–kinetic projection](vector-gaugino-cubic-matching.md) now has both ordinary cubic vertices: the physical gaugino–vector term and the gaugino gauge-antifield term.
