# Retained-F superpotential cubic: a physical mixed diagram pair

Consider a massless Abelian gauge theory with invariant cubic \(W=y_{ijk}\phi^i\phi^j\phi^k/6\). Keep \(F,\bar F,D,B'\), use the physical \(\sigma=1\) gauge and sterile-partner Majorana BMHV, and compare with original-edge heat at fixed nonexceptional external momenta. Put \(a_i=ge_i\); the result here is at order \(\hbar g^2 y\). We compute two diagram sets that enter the \(\xi F^i\Psi^j\phi^k\) Ward identity: the ordinary \(F^i\phi^j\phi^k\) vertex, and the ordinary \(\phi^k\Psi^i\Psi^j\) contributions in which the **marked** exterior spinor \(i\) is attached to the superpotential vertex. Then compute the nonlinear barred-spinor antifield contribution and combine all terms of this off-shell field projection. The result distinguishes ordinary finite-momentum diagrams, the associated cutoff-removed local restoring term, and the separate finite-scale master equation.

At pure \(y^2\bar y\), both ordinary holomorphic cubics are zero by incidence in this off-shell action. A primitive with three exteriors and only cubics is a triangle with exactly one exterior per vertex. An antiholomorphic vertex cannot supply any of \(F,\phi,\Psi_L\). Splitting two exteriors off at one vertex would introduce a bridge, not a primitive. There is no quartic from integrating out \(F\) since it was retained. This vanishing does not apply to off-shell nonholomorphic vertices or marked operator insertions.

## 1. All four auxiliary–scalar triangles at \(g^2 y\)

Take the external \(F^i,\phi^j,\phi^k\) momenta \(P,Q,R\) with \(P+Q+R=0\). Let the vector or \(D\) spectator enter the \(j\) terminal with \(\ell\), and the \(k\) terminal with \(-\ell\); set \(m=Q+\ell\), \(n=\ell-R\). Then the two internal scalar momenta at the \(j,k\) terminals are \(-m,+n\). The external \(F^i\) must be at the bare \(-y F^i\phi^j\phi^k\) differentiated vertex; its two scalar half-edges are internal. The two remaining vertices are either scalar-vector or scalar-\(D\) currents. The four choices are \(VV,VD,DV,DD\). There is no Faddeev–Popov interaction in this degree, no direct \(F\) coupling to the gauge multiplet, and no quartic that joins two remaining scalar ends while providing two holomorphic scalar exteriors. Thus there are no additional one-loop primitive diagrams.

Relative to the tree and with \(\hbar a_j a_k\) stripped, their ordered numerator contributions in denominator units \(\ell^2m^2n^2\) are
\[
 \begin{array}{c|r}
 VV &(2Q+\ell)\cdot(2R-\ell)\\
 V_j D_k &-(2Q+\ell)\cdot\ell\\
 D_j V_k &+(2R-\ell)\cdot\ell\\
 D_j D_k &-\ell^2
 \end{array}
\]
The plus sign of the three-vertex connected action coefficient cancels against no additional sign on the tree-normalized \(F\) vertex. The current on each scalar terminus has \(a(\phi_{\rm in}-\bar\phi_{\rm in})_\nu\), the ordinary auxiliary current is \(-a\), and the oriented \(\langle V(\ell)D(-\ell)\rangle=+\ell/\ell^2\) reverses under \(\ell\mapsto-\ell\). The \(DD\) contact is negative; its original heat profile remains even though its denominator cancels. On all four graphs the same three profiles multiply the numerator. The sum is the exact full-dimensional
\[
   (2Q+2\ell)\cdot(2R-2\ell)=-4\,m\cdot n .
\]
In particular the ordinary relative logarithmic pole is \(-4a_j a_k\) in dimensions and at the heat cutoff, using units \(\hbar/(4\pi)^2\), with no bare evanescent angular factor in this scalar sum.

## 2. Three potential-Yukawa triangles with the exterior \(i\) marked at \(W\)

Keep the same external routing now with \(\Psi^i,\Psi^j,\phi^k\). Normalize to tree ordered chiral Hessian \(-y_{ijk}C_dP_L\). This is the useful marked split: in \(s_\xi\Psi=M_\xi F\), it is \(i\) that will be replaced by the spinor \(M_\xi F^i\). Here \(M_\xi\) is the tree spinor map linear in the rigid ghost. The opposite assignment with marked \(j\) is not counted again. The tree \(s_\xi\bar F\) replacement rule of [the auxiliary computation](rigid-auxiliary-and-scalar-kinetic.md) covers the marked end **when its vertex is a gauge interaction**, not when its vertex is from \(W\). Indeed, the \(F\)-linear variation of the potential Yukawa cancels the variation of \(-F^i\partial_i W\) through \(\phi\) in the bare action, so no \(\xi\bar F^\ddagger\) potential vertex is generated. This explains why the set computed here occurs in the remainder when organizing the rigid Ward row by its physical Majorana endpoint; it does not assume a quantum identity.

With the marked exterior on the potential vertex, its internal ends must be one matter fermion and one scalar. The other two exteriors can (a) sit at a matter-fermion vector current and a scalar-vector or scalar-\(D\) current; or (b) sit at two conjugate gauge-Yukawa vertices connected by a gaugino. The Abelian matter vector has no \(\Psi\Psi D\) term; the retained \(F\) has no gauge Yukawa. No quartic contains an exterior fermion of the required type. These are exactly three triangles for this marked subset.

For (a) route the active matter fermion from the marked vertex to the exterior \(j\) by \(m\). The scalar-vector or scalar-\(D\) terminal supplies \(2R-\ell\) or \(-\ell\), respectively, including the sign of the oriented mixed covariance in the latter. The sum of their factors (without \(a_k\)) is \(-2n\), and the differentiated bosonic covariance adds a minus. The signed fermion Schur chain uses
\[
 (-y_{ijk}C_dP_L)\,(-i\bar{\not m}C_d^{-1})\,
         (-ia_j C_d\bar\gamma_\nu J),\qquad J=P_L-P_R.
\]
The last factor is the skew transpose of the matter vector current. Removing the tree matrix leaves \(-2\bar{\not m}\bar{\not n}\) on the physical left block in units \(a_j a_k\).

For (b) the internal scalar from the potential vertex to \(j\) has momentum \(m\) in magnitude. The matter fermion and gaugino on the ordered path from the potential vertex to \(k\) to \(j\) have momenta \(-n,-\ell\), respectively. The two gauge Yukawas have coefficients \(+i\sqrt2 a_k\) on the right-projector insertion at \(k\) and \(+i\sqrt2 a_j\) on the skew-transposed left-projector block at \(j\); the Majorana covariance derivative is \(-P A_{\Psi\Lambda} P\). With the \(-y_{ijk}\) and the two covariance phases this yields, relative to tree, \(-2\bar{\not n}\bar{\not\ell}\) on the physical left block. The matter covariance is barred and the full gaugino hat is killed by the opposite chiral projectors. There is no closed fermion determinant or extra exterior Majorana half in either chain.

Thus at generic momenta the summed tree-normalized numerator of the three marked graphs is
\[
       -2\bar{\not m}\bar{\not n}-2\bar{\not n}\bar{\not\ell}.
\]
Its DR angular factor at the UV jet is \(-4(4/d)\), whereas that of the four auxiliary graphs above is \(-4\). The contracted denominator \(m,n,\ell\) and the three original profiles are the same. Each set is nontrivial; setting a mixed or auxiliary graph to zero would alter the pole itself.

## 3. Exact difference and the surviving sterile local term

Since \(\ell=m-Q\), the Majorana Clifford anticommutator gives the exact difference, **marked Yukawa minus auxiliary scalar vertex**, in the common tree-normalized units:
\[
 \frac{\hbar a_j a_k}{\ell^2m^2n^2}
       \big(2\bar{\not n}\not Q+4\hat\ell^2\big) ,
\]
to be integrated with the ordinary measure and the three common original profiles in heat (no hat term there). The first term is explicitly proportional on the right to the exterior free equation of motion of \(\Psi^j\). It is UV-integrable and common to both prescriptions. One can verify it without choosing on-shell states: after a barred simplex shift its integral is
\[
 \frac{2\hbar a_j a_k}{(4\pi)^2}\!
 \int_{\substack{x_0+x_1+x_2=1\\x_i\ge0}}
 \frac{[-x_1\not Q+(x_2-1)\not R]\not Q}
      {x_0x_1 Q^2+x_0x_2 R^2+x_1x_2(Q+R)^2}\,dx_1 dx_2 .
\]
In particular it is not a proof of vanishing at generic momentum; no external EOM has been used in the derivation. It is canceled by an independent nonlinear antifield diagram sum below.

The second term is local after the DR radial residue: \(\int \hat\ell^2/(\ell^2m^2n^2)\to -1/[2(4\pi)^2]\) by the same full-dimensional angular and UV pole argument as in the [sterile gauge calculation](sterile-matter-gauge-breaking-gaugino.md). It gives **\(-2a_j a_k\)** in units \(\hbar/(4\pi)^2\) to the marked-minus-auxiliary projection in BMHV, with no counterpart in heat. Equivalently, \(4/d=1+\eta/2+\cdots\) for \(d=4-2\eta\), so the pole \(-4\) gives the finite \(-2\) on the marked side only. No fitting to an imposed SUSY relation is involved. Holding the marked representative fixed, a \(-2\hbar a_j a_k/(4\pi)^2\) finite shift on the relative \(F^i\phi^j\phi^k\) coefficient cancels this **isolated local** mismatch; it is symmetric in \(j,k\) but need not be symmetric in the choice of auxiliary index \(i\). This last statement is a projected choice, not a simultaneous choice of the full canonical or supersymmetric normalization.

## 4. The nonlinear barred-spinor antifield cancels the exterior-EOM function

The missing primitive is \(\xi\bar\psi^\ddagger_j F^i\phi^k\). It is the **barred** spinor antifield, not the unbarred one: the free Majorana equation conjugate to \(\bar\psi_j\) produces the exterior \(\Psi^j\). There are two diagrams. Put the exterior \(F^i(P)\) at the potential vertex, the exterior \(\bar\psi^\ddagger_j(Q)\) at the rigid connection with one vector and one \(\bar\phi_j\), and the exterior \(\phi^k(R)\) at either a scalar-vector or scalar-\(D\) terminal. Use exactly the same \(\ell,m,n\) momenta as above. The bare rigid connection at the antifield vertex is \(b a_j L_\mu(\xi)V_\mu\bar\phi_j\,\bar\psi^\ddagger_j\), with \(b=-i\sqrt2\) and \(L_\mu(\xi)=\xi\sigma_\mu\) on this physical chiral block of the Majorana transformation. The ordinary \(F\) vertex contributes \(-y_{ijk}\), and including the mixed-vector contraction the two scalar termini contribute \(a_k(2R-\ell)-a_k\ell=-2a_k n\). The crossed action sign for three vertices is plus. Therefore the ordinary nonlinear antifield density has the coefficient
\[
   +\,2\hbar b\,y_{ijk} a_j a_k\,L_\mu(\xi)\bar n_\mu
\]
times \(F^i\phi^k\bar\psi^\ddagger_j\), divided by the same three denominators and with their original heat profiles. There is no competing ghost primitive at \(\sigma=1\), and no rigid quadratic bridge is counted. Multiplying by the tree equation from varying \(\bar\psi_j\) contributes \(+\bar\sigma^\nu Q_\nu\Psi_j\) with the pinned Fourier and action phase \(-i\bar\psi\bar\sigma\partial\psi\). The chiral Majorana conversion \(\sigma^\mu\bar\sigma^\nu=-(\gamma^\mu\gamma^\nu)|_L\) then gives
\[
  -\,2\hbar b\,y_{ijk}a_j a_k\,\bar\xi\,\bar{\not n}\not Q\,\Psi_L^j
\]
times \(F^i\phi^k\) and the same loop weight. This sign is opposite to the first term of section 3: the tree potential-Yukawa variation through \(s_\xi\Psi\) has \(+b y_{ijk}\), whereas the ordinary \(F\phi\phi\) variation through \(s_\xi\phi\) has \(-b y_{ijk}\). The cancellation is at the integrand level, including profiles and at generic external momenta.

For the complementary ordinary Yukawa diagrams with the marked \(i\) endpoint at a **gauge** vertex, replacing that endpoint by \(M_\xi\bar F^\ddagger_i\) gives precisely the corresponding \(\bar F^\ddagger_i\) diagrams with their same signs and profiles, as follows by replacing the spinor at the chosen classical gauge-current or gauge-Yukawa vertex before contracting the other legs. The \(-\bar F_i F^i\) variation cancels those contributions once and only once. Other quadratic rigid variations of \(\phi\) and \(\Psi_L\) have no ordinary first-loop primitive in this Abelian gauge, and their pure superpotential interaction has no antifield. At this coupling and field degree the remaining tree variations have a barred exterior, a vector-multiplet spinor, or the wrong number of auxiliaries. This leaves the \(4\hat\ell^2\) term as the local remainder of the stated cutoff-removed physical projection: it vanishes in four-dimensional heat at the ordinary-graph level and is canceled in sterile DR by the projected \(F\phi\phi\) term in section 3. This does not prove the finite-\(L\) BV cut equation, a single compatible scheme for all nonlinear rows, or \(Q_1\) on renormalized composites.

[Replay](replay-superpotential-mixed-cubic.js) checks all four auxiliary signs, the generic-momentum Clifford reduction, the independent antifield EOM cancellation, and the sterile residue factor.
