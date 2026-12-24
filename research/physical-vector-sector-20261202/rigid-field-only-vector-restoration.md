# Local physical vector SUSY Ward projection and compatible cubic restoration

Assemble the one-loop local master-equation row with external \(\xi,V,\bar\phi,\Psi\) in the massless Abelian \(W=0\), off-shell physical standard gauge. Use the independent ordinary diagrams and the independent \(c\bar\phi\phi,c\Psi\Psi\) gauge-restoring shifts. No equation of motion, removal of \(D,B',F\), or twisted reduction is taken. The result fixes a **local** restoring representative compatible with the previously tested \(\xi D\bar\phi\Psi\) projection. It does not claim the finite-scale BV cut identity, the full nonlocal 1PI Ward function, or the complete physical \(Q_1\).

## 1. Signed local variation in the Majorana coordinates

Let \(a=ge_i\) for the exterior flavor, \(b=+i\sqrt2\), \(\Psi_L=P_L\Psi\), and let \(\bar\xi\) denote the row formed from the constant chiral ghost by charge conjugation, in the tree normalizations of the [physical BV action](../../article_current/sec3_action_gauges.tex). Write \(F^V_{\mu\nu}=\partial_\mu V_\nu-\partial_\nu V_\mu\) for the Abelian curvature, to distinguish it from the matter auxiliary \(F\). Put
\[
  \Gamma^{\mu\nu}=\tfrac12[\gamma^\mu,\gamma^\nu],\qquad
  \nabla_\mu\Psi_L=(\partial_\mu+ia V_\mu)\Psi_L,\qquad
  \nabla_\mu\bar\phi=(\partial_\mu-ia V_\mu)\bar\phi.
\]
The sign of \(b\) is for the Majorana row: on the upper physical block \(\bar\xi^a=-\xi^a\) and \(\bar\Lambda^a=-\lambda^a\), so the scalar transformation and chiral Yukawa have the same \(b=+i\sqrt2\) in this row convention. Use the following two tensors with the ghost at the left of the spinor order:
\[
 {\cal M}=\int (\nabla_\mu\bar\phi)\bar\xi\,\nabla_\mu\Psi_L,\qquad
 {\cal C}=\tfrac12\int\bar\phi\,\bar\xi\,\Gamma^{\mu\nu}[\nabla_\mu,\nabla_\nu]\Psi_L .
\]
At the specified external fields the scalar kinetic term gives \(b{\cal M}\) from \(s_\xi\phi=b\bar\xi\Psi_L\). Its only additional term with a varied connection carries an exterior gaugino and is not in this row.

The fermion kinetic variation selects the barred-spinor transformation. In the Majorana chiral blocks of the manuscript the two factors are \(i\sigma^\mu,i\bar\sigma^\nu\); their product on the physical chiral block is \(\delta^{\mu\nu}+\Gamma^{\mu\nu}\). Thus the tree signed variation is
\[
 -b\int(\nabla_\mu\bar\phi)\bar\xi(\delta^{\mu\nu}+\Gamma^{\mu\nu})\nabla_\nu\Psi_L
 =-b{\cal M}+b{\cal C}.
\]
For the sign, the action has \(-i\bar\psi\bar\sigma^\nu\nabla_\nu\psi\) and the barred spinor varies with \(+\sqrt2\,\xi\sigma^\mu\nabla_\mu\bar\phi\); converting \(\sigma^\mu\bar\sigma^\nu\) to the Majorana chiral block contributes the minus. Covariant integration by parts on the antisymmetric term gives \(-\tfrac12[\nabla_\mu,\nabla_\nu]\) because \(\Gamma\) is antisymmetric; no scalar or fermion EOM is used.

For the Yukawa, the tree chiral term is \(ba\,\bar\phi\,\Lambda^T C_d P_L\Psi\) in the ordered spinor convention. The curvature part of the tree \(\Lambda\) transformation, **with the gaugino index raised in this bilinear**, gives
\[
 (s_\xi\Lambda_{\rm curv})^T C_d P_L
   =-\tfrac i2 \bar\xi\,\Gamma^{\mu\nu}P_L F^V_{\mu\nu}.
\]
Indeed the lower chiral index varies with \(-i\sigma^{\mu\nu}\xi_{\rm lower}\); the antisymmetric two-spinor pairing moves the traceless \(\sigma^{\mu\nu}\) to the other slot with a minus, and the physical Majorana chiral block obeys \(\Gamma^{\mu\nu}|_L=-2\sigma^{\mu\nu}\). Hence this variation of the Yukawa equals \(-b{\cal C}\) since \([\nabla_\mu,\nabla_\nu]=iaF^V_{\mu\nu}\) on this representation. These signs cancel the tree metric and curvature terms separately.

## 2. Restore the two currents first, and keep derivative and connection insertions distinct

All renormalization symbols below are first-order shifts relative to the tree coefficients; a common overall \(\hbar\) can be included in the symbols. Let \(z_\phi,z_\psi\) be the local kinetic coefficients, \(j_\phi,j_\psi\) the physical scalar/fermion vector-current coefficients, \(\alpha\) the scalar transformation shift, and \(\beta_\partial,\beta_V\) the barred-spinor transformation shifts on its derivative and connection parts. Let \(y\) be the relative chiral Yukawa term, \(m\) the relative \(D\bar\phi\phi\) term, \(u_C,u_D\) the relative rigid curvature and auxiliary pieces of \(s_\xi\Lambda\). Gauge coupling and vector coordinates are kept fixed at the common normalization.

Before equating coefficients, the signed vector-degree variation has one scalar-current term \(+b(j_\phi+\alpha){\cal M}|_V\), and two fermionic terms:
\[
 \begin{aligned}
 -b(z_\psi+\beta_V)&\int(-iaV_\mu\bar\phi)\bar\xi(\delta^{\mu\nu}+\Gamma^{\mu\nu})\partial_\nu\Psi_L,\\
 -b(j_\psi+\beta_\partial)&\int(\partial_\mu\bar\phi)\bar\xi(\delta^{\mu\nu}+\Gamma^{\mu\nu})(ia V_\nu)\Psi_L .
 \end{aligned}
\]
The first uses the kinetic vertex varied by the SUSY **connection**; the second uses the ordinary fermion current varied by the **derivative**. Treating either as a duplicate of the other before matching the coefficients would miss the independent derivative terms.

The directly restored [scalar](exterior-scalar-gauge-breaking.md) and [Majorana](exterior-matter-majorana-gauge-breaking.md) gauge projections give \(j_\phi=z_\phi,\ j_\psi=z_\psi\) for the local one-derivative and degree-zero vector currents. These local polynomials are unique in this Abelian normalization: for two scalars the parity-even current with one derivative and antisymmetric charge flow is proportional to the difference of scalar momenta; the fermion current has just its physical vector gamma at degree zero. The gauge-restoring coefficients are indeed big enough for this step: the scalar raw shift relative to its kinetic term was \(+2/3\) in DR or \(-3\log(3/2)-5/3\) in heat, and the fermion raw shift relative to kinetic was \(+1\) or \(-2\log(3/2)\), respectively. The signed shifts computed in those files remove the differences. The local rigid [derivative and connection calculations](rigid-matter-vector-connections.md) show independently that \(\beta_\partial=\beta_V=\beta\) after the quadratic restoration is completed by the covariant derivative. This combines the two fermionic terms into \(-b(z_\psi+\beta)({\cal M}-{\cal C})|_V\). This use of the computed off-shell coefficients does not assume the full rigid Ward identity.

The local metric variation consequently vanishes by \(z_\phi+\alpha=z_\psi+\beta\), the independently restored quadratic constraint. Adding the Yukawa curvature change \(-b(y+u_C){\cal C}|_V\) leaves
\[
 b\,[z_\psi+\beta-y-u_C]\,{\cal C}|_V .
\]
For a momentum projector, take the external vector momentum \(p=e_1\) and its polarization \(e_3\). At \(\bar\phi\) momentum \(r=e_2\) and \(\Psi\) momentum \(-p-r\), the tree metric tensor vanishes because its first-degree factor is \(-a(p+2r)\cdot e_3\), while the curvature is proportional to \(-a\Gamma^{13}\), which is nonzero. Changing \(r\) to \(\pm e_3\) and subtracting the two rows isolates the metric term instead, with the curvature independent of \(r\). These tests neither require an on-shell polarization nor set the residual ghost momentum or matter momentum to zero.

## 3. Both physical cubic projections in the same coordinates

The directly computed ordinary [cubic matter graphs](rigid-matter-auxiliary-cubic.md) have no local \(m\) or \(y\) in the minimal conventions: the sums have improved UV power counting, and their common nonlocal finite functions were not replaced by local terms. The relevant Abelian adjoint antifield projections have \(u_C=u_D=0\) before an independent choice of finite normalization; the linear vertices cannot be vertices of 1PI primitive loops, and no nonlinear Abelian gaugino antifield couples to matter. Choose these coefficients fixed, and choose \(\alpha=0\) as in the quadratic calculation. The remaining vector curvature defect in units of its tree \(b{\cal C}|_V\) is then
\[
 z_\phi^{\rm DR}=\frac{\hbar a^2}{(4\pi)^2}\frac23,\qquad
 z_\phi^{\rm HK}=\frac{\hbar a^2}{(4\pi)^2}\frac32 .
\]
These are **not** ordinary one-loop Yukawa graph values. They arise after the kinetic and gauge-current subtractions and the matched antifield restoration. They are the remaining finite local mismatch in the indicated coordinates.

The compatibility equations are
\[
 y+u_C=z_\psi+\beta=z_\phi+\alpha,\qquad
 m+\alpha=y+u_D .
\]
The second equation follows from the \(+i\sqrt2 a D\bar\phi\,\xi\psi\) variation of the auxiliary matter term and the opposite variation of the Yukawa through \(s_\xi\Lambda|_D\). Thus at fixed vector transformation coefficients it is necessary to move the auxiliary scalar current and chiral Yukawa **together**. A restoring representative in the previously chosen coordinates adds
\[
 y=m=+\frac{\hbar g^2e_i^2}{(4\pi)^2}
  \begin{cases}
    2/3 & \text{sterile BMHV},\\[2pt]
    3/2 & \text{original-edge heat}.
  \end{cases}
\]
This multiplies their respective tree polynomials with the same sign; changing only the Yukawa would spoil the auxiliary row. Heat minus DR is \(+5/6\) in the same stripped units. With another finite normalization one can instead remove \(z_\phi\) from both the scalar kinetic term and the restored scalar current, undo its finite \(\beta\) shift, and keep \(m=y=0\) at these projections. The displayed coefficients specify the stated relative coordinate choice, not a regulator-independent physical supercharge correction.

[Replay](replay-rigid-field-only-vector.js) constructs the four-direction Clifford products, tests the curvature and metric projectors, and checks the consistency of both cubic rows and the signed current restoring shifts.
