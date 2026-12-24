# Separate bulk BMHV defect on the local curvature source with matter exterior

Compute only the bulk Ward insertion \(-\Delta_0 O_{F,d}/\hbar\) at one loop in the ordinary source \(O_{F,d}=F^a_{MN}F_a^{MN}/4\), in the \(\xi\,\bar\phi(p)\Psi_L(q)\) field projection. This is distinct from the [literal marked evanescent term](curvature-squared-evanescent-matter-source.md), which is not counted below. Work with the four-dimensional chiral ghost, full scalar covariant derivative and full gaugino continuation, barred interacting matter-fermion derivative, and the physical/sterile Majorana pair of [the manuscript](../../article_current/sec3_dr_oneloop.tex). Take \(p^2,q^2,(p+q)^2>0\) with nonzero source transfer. The auxiliaries \(D,B',F\) are retained. Let \(b_0=+i\sqrt2\), so \(s_\xi\phi=b_0\bar\xi\Psi_L\) in the physical Majorana row, and let \(C_R\) be the matter Casimir.

## 1. Which bulk defect vertices can reach the source?

At this coupling degree the source has two vector endpoints, both internal. A one-loop bridgeless graph has two internal slots per ordinary vertex on the cycle. Its cubic bulk choices each therefore have one exterior matter end and one vector end to receive the marked tensor. A quadratic bulk defect may instead split a line of the two-cubic skeleton; it must then lie on the single spectator, unless it is a pure vector-multiplet quadratic defect. There is no latter defect at zero gauge coupling, where the full-dimensional free vector multiplet is rigid invariant. An ordinary even quartic cannot supply this exterior pair. The odd bulk defect itself **can** give a quartic seagull with one rigid ghost, two vectors and the exterior \(\bar\phi,\Psi\); see the [literal BMHV Ward completion](curvature-squared-literal-bmhv-ward.md). Nonlinear terms in \(O_F\) have three or more internal vector slots and cannot enter this primitive. Diagrams with a source bridge belong to a different sewing term.

The quadratic marked tensor \(K_{MN}(a,b)=-a\cdot b\,\delta_{MN}+b_Ma_N\) kills all \(VD,VB'\) covariances by separate transversality. It has no canonical ordinary propagation to a matter antifield or a Faddeev–Popov end. A ghost-containing mixed defect cannot satisfy the two vector ends, external fields and spectator species together at this degree. A pure-gauge Fierz vertex, or a cubic matter defect without a vector leg, likewise cannot be one of the two terminals. The relevant field-only cubic pieces of the positive bulk variation \(\Delta_0|_{\xi^1}\) are therefore precisely those with \(V\bar\phi\,\Psi\) or \(V\bar\phi\,Z\). In the sign convention used here insertion of a positive odd bulk term in the action produces \(-\Delta_0 O_{F,d}/\hbar\) in the connected source derivative, with the odd marker at the far left.

## 2. Derive the physical and sterile pieces before contraction

In the physical chiral block write \(\Gamma^{MN}=[\gamma^M,\gamma^N]/2\). Use \(M_{\rm all}=(\nabla_M\bar\phi)\bar\xi\nabla^M\Psi_L\) and \(C_{\rm all}=\tfrac12\bar\phi\bar\xi\Gamma^{MN}[\nabla_M,\nabla_N]\Psi_L\), and write \(M_{\rm bar},C_{\rm bar}\) for the corresponding barred expressions. The three relevant action variations, with \(b_0\) stripped, are \(M_{\rm all}\) from the scalar kinetic term, \(-M_{\rm bar}+C_{\rm bar}\) from the physical matter Majorana kinetic term, and \(-C_{\rm all}\) from varying the gaugino through the gauge Yukawa. The signs follow from the [signed metric/curvature variation](rigid-field-only-vector-restoration.md); minimal couplings are kept where the variation has a vector. At this order it leaves \(b_0(M_{\rm all}-M_{\rm bar})-b_0(C_{\rm all}-C_{\rm bar})\). Mixed barred–hatted \(\Gamma\) pieces in the curvature term flip physical chirality and are killed between the chiral ghost and \(P_L\) from the Yukawa. In each terminal graph the remaining pure-hat curvature tensor has its hatted vector index along the single loop hat momentum after the other terminal and \(K_{MN}\) are contracted. The \(\Gamma^{mn}\hat k_m\hat k_n\) contribution is exactly zero. The metric piece alone consequently survives in the physical-fermion terminals.

For the sterile piece, modulo a total derivative the two cross terms of the hatted kinetic action equal \(\bar\Psi\hat{\not\partial}Z\). Since \(s_\xi Z=0\), variation of \(\bar\Psi\) is the same physical covariant-gradient row that gives the fermion kinetic variation (the full covariant derivative on the physical chiral spinor row is barred). Its term in \(\Delta_0\) is
\[
 -b_0(\nabla_\mu\bar\phi)\bar\xi\,\bar\gamma^\mu\hat{\not\partial}Z .
\]
In particular a vector in this term comes from the barred connection of the varying \(\bar\Psi\), not from charging \(Z\). The other quadratic auxiliary variation involving \(Z,F\) cannot feed the current terminals.

The candidate quadratic spectator defect can now be tested directly. In a routing with \(\bar\phi(-k)\) and internal \(\Psi(k)\) or \(Z(k)\), the two free terms above are proportional to \(b_0\bar\xi(t\,\Psi-KH Z)\), where \(K=\bar{\not k}\), \(H=\hat{\not k}\), \(t=\hat k^2\). The other end is an ordinary physical matter current. The \(\Psi\Psi\) and \(Z\Psi\) covariances carry \(-iK C_d^{-1}/k^2\) and \(-iH C_d^{-1}/k^2\), respectively, so their joint numerator is \(tK-KH^2=0\). This is a signed cancellation of both paths before integration, not a statement that there is no quadratic sterile defect. The same cancellation follows from the exact free endpoint covariance identity on the physical \(\phi,\Psi\) subblock.

## 3. Three signed contributions to the same triangle

Put \(a=k+p,\ b=q-k\) at the two source legs, with \(x\) the \(\bar\phi(p)\) terminal and \(y\) the \(\Psi_L(q)\) terminal. The respective incoming vector momenta there are \(-a,-b\). Let \(P=\not p,\ Q=\not q,\ A=\bar{\not a},B=\bar{\not b},K=\bar{\not k}\) and \(x_1'=\bar k\cdot p,\ x_2'=\bar k\cdot q,\ z=p\cdot q,\ u=k^2\). The common denominator is \(k^2a^2b^2\). Strip the positive \(b_0\hbar g^2 C_R\), leaving \(\bar\xi\) and \(\Psi_L\) as exterior row and column, respectively.

1. **Physical metric defect at the \(\Psi_L\) terminal.** The spectator is a scalar and the ordinary scalar current at \(x\) reduces to \(-2p_M\) by transversality. In the defect, the internal \(\bar\phi\) momentum is \(-k\); the linear hat metric current at \(y\) is \(+b_0g\,\hat k_N\), since \((\partial_{\hat m}\bar\phi)\,igV^{\hat m}\Psi\) gives \(+g\hat k_N\). Hence \( -2p_M K_{MN}(a,b)\hat k_N=-2t(z-x_1')\).

2. **Physical metric defect at the \(\bar\phi\) terminal.** The matter kinetic term has no ordinary hatted gauge current at \(y\). The hatted linear metric vertex at \(x\) arises instead from \(-igV_{\hat m}\bar\phi\,\partial^{\hat m}\Psi\) with internal \(\Psi(k)\), again \(+b_0g\,\hat k_M\). With the current at \(y\) barred, \(\hat k_MK_{M\nu}(a,b)=-t\bar a_\nu\). The spin phases of the ordinary matter covariance and current are \((-i)(+i)=+1\); this leaves \(-t K A\).

3. **Sterile kinetic defect at the \(\bar\phi\) terminal.** The linear vector term in the variation of the hatted kinetic action above is \(-b_0g\,\bar\xi\bar\gamma^\mu H Z V_\mu\bar\phi\). Its hat chain together with the \(Z\Psi\) covariance gives \(H^2=t\), and both vector indices of the mark are now barred, while \(a\cdot b\) is full-dimensional. In the physical matter-current order the spin coefficient is \(-t K_{\mu\nu}(a,b)\bar\gamma^\mu\bar\gamma^\nu=t[4(a\cdot b)-BA]\).

The relative signs are fixed separately; no SUSY matching condition was used to infer one from the others. There is no closed-spinor-loop sign, extra Majorana half or doubled orientation. Summing the three gives the exact finite-momentum normalized numerator
\[
      t[-4u+4x_2'-2x_1'-QK+PQ],
\]
using \(K+B=Q\) and \(QP+PQ=2z\). Only the spectator is through the bulk defect in the two-valent analysis; these three cubic contributions are alternatives to, not additional dressings of, that canceled box.

## 4. Residue and independently computed angular jet

In the simplex with \(x_0,x_1,x_2\) assigned to \(k,a,b\), shift the barred numerator to center with \(s=-x_1p+x_2q\) and squared mass \(\Delta=x_0x_1p^2+x_0x_2q^2+x_1x_2(p+q)^2\). Odd centered terms vanish. The residue of \(\int t/(\ell^2+\Delta)^3\) is \(-1/[2(4\pi)^2]\); that of \(\int t\ell^2/(\ell^2+\Delta)^3\) is \(+3\Delta/[2(4\pi)^2]\), by angular \(h/d\) and radial reduction, \(h=d-4=-2\eta\). The latter equals \((h(d+2)/8)I_1(\Delta)\) before the limit. Thus, normalized on the simplex, the finite coefficient is
\[
 -6\langle\Delta\rangle-\tfrac12\langle
       -4s^2+4s\cdot q-2s\cdot p-Q\not s+PQ\rangle .
\]
The simplex averages are \(\langle\Delta\rangle=(p^2+q^2+z)/6\), \(\langle s\rangle=(q-p)/3\), \(\langle s^2\rangle=(p^2+q^2-z)/6\).

As an independent check, expand \((k^2a^2b^2)^{-1}\) through degree two with \(k^2=u\). Before the radial pole, the dimension-dependent angular residue multiplier equals
\[
 h\left[\frac{PQ}{d}
  -\frac{2(4z-3q^2-2p^2+PQ)}{d(d+2)}
  +\frac{4(p^2+q^2)}{d}
  -\frac{16(p^2+q^2-z)}{d(d+2)}\right].
\]
Here contraction of two barred loop components with \(t\) has angular coefficient \(h/[d(d+2)]\); no preliminary four-dimensional numerator was taken. The bracket at \(d=4\) is \(p^2/2+7q^2/12+z/3+PQ/6\). Multiplying the \(1/\eta\) pole by \(h=-2\eta\) agrees with the simplex result. Fixed nonexceptional momenta justify absence of an additional IR pole.

In units \(\hbar g^2 C_R/(4\pi)^2\) relative to \(b_0\bar\xi\Psi_L\), the signed contribution of the three **bulk defect triangles** is therefore
\[
   -p^2-\frac76q^2-\frac23\,p\cdot q-\frac13\not p\not q .
\]
Its coefficient in the basis \((p+q)^2,p^2-q^2,p\cdot q,\not p\not q\) on the first tensor is \(-13/12\). The [marked literal-minus-barred insertion](curvature-squared-evanescent-matter-source.md) is a different graph family and contributes \(-1/2\) on that tensor. The two numbers alone are not the complete direct primitive: the [quartic bulk completion](curvature-squared-literal-bmhv-ward.md) adds \(-5/6\) to the bulk \(\rho^2\) coefficient, making the complete bulk result \(-23/12\), or \(-29/12\) including the outgoing avatar term once. Neither value includes ordinary source matching or a chosen finite bulk/antifield action. The independent heat canonical cut and any tree counterterms required by the matched Ward identity remain separate.

[Replay](replay-curvature-squared-bulk-matter.js) checks the quadratic cancellation, signed three-terminal polynomial, and the independent angular and simplex extractions.
