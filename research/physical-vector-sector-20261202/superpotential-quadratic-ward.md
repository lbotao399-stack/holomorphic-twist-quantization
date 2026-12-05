# Cubic superpotential: retained-auxiliary quadratic Ward and a mixed scalar gauge defect

Take massless \(W(\phi)=y_{ijk}\phi^i\phi^j\phi^k/6\), with \(y\) completely symmetric and \(\bar y\) its conjugate. Define the external flavor matrix \(Y_{i\bar j}=\sum_{m,n}y_{imn}\bar y_{jmn}\). Compute the pure \(y\bar y\) one-loop physical quadratic coefficients for a chiral multiplet, retaining \(F,\bar F\), in original-edge heat and sterile-partner BMHV. Turn off ordinary gauge interactions in this homogeneous coupling degree; \(D,B'\) are not eliminated. Then separately turn on one gauge coupling to compute the \(g\,y\bar y\) **sterile BMHV** gauge defect with exterior scalars in an Abelian invariant superpotential. All momentum integrals below are at fixed physical Euclidean \(p^2>0\), or nonexceptional physical external triples for the mixed row.

## 1. Signed microscopic vertices

The bare chiral vertices are \(-y_{ijk} F^i\phi^j\phi^k/2\) and \(+y_{ijk}\phi^k\psi^{ai}\psi_a^j/2\), and their barred conjugates. In the four-component ordering of the [physical BV action](../../article_current/sec3_action_gauges.tex), write the two **skew Hessian** matrices for the fermionic potential as \(U_L=-C_d (y\cdot\phi)P_L\), \(U_R=-C_d (\bar y\cdot\bar\phi)P_R\), with \(P_L,P_R\) the physical projectors. The minus in the first block is the change from \(\psi^{ai}\psi_a^j\) to the column-first pairing \((\Psi^i)^T C_d P_L\Psi^j\), and the barred block has the same minus in the conjugate column basis. Symmetry of \(y\) makes the Hessians skew under the integrated transpose. The free physical fermion covariance in the sterile scheme is \(-i\bar{\not k}C_d^{-1}/k^2\), with the same full denominator as the sterile pair; the four-dimensional heat covariance has \(-i\not k C_d^{-1}h(k)/k^2\). The complex scalar has \(h(k)/k^2\), and the \(F,\bar F\) covariance is \(-h(k)\) in heat (\(-1\) in DR), not a freely deletable edge. Here \(h(k)=e^{-\varepsilon k^2}-e^{-Lk^2}\) on each original edge. As elsewhere, the crossed effective-action coefficient of two distinct action vertices is negative. Denote by \(I_{11}(p)\) the ordinary two-edge bubble including its measure; in heat it carries both profiles.

## 2. The three quadratic kernels

* **Auxiliary \(F,\bar F\).** The two bosonic vertices have product \(y\bar y/4\); there are two scalar pairings. The ordinary quadratic coefficient is \(-\tfrac12 Y I_{11}(p)\) relative to a unit \(\bar F F\) monomial. Since the tree coefficient is \(-1\), the relative shift is \(+\tfrac12\hbar Y I_{11}(p)\). No superpotential fermion can attach directly to exterior \(F\).

* **Matter Majorana.** One mixed quadratic per exterior spinor leads to the Schur term \(+UPU^T\); \(U^T=-U\) and the covariance contributes \(-i\). Only \(LR\) and \(RL\) scalar pairings occur, and the two chiral spin words sum to \(\bar{\not k}\). The net ordered Hessian numerator is \(+iC_d Y\bar{\not k}\). It contains no extra determinant half or closed fermion-loop sign. Reflection of the two equally profiled propagators replaces \(\bar k\) by \(p/2\) for the kinetic momentum \(p\), so the relative shift is \(+\tfrac12\hbar Y I_{11}(p)\), exactly as for \(F\).

* **Complex scalar.** The \(F\)-scalar bubble has two choices of the external scalar at each \(F\phi\phi\) exit, removing both cubic halves. The auxiliary covariance is negative and cancels the crossed action minus. In denominator units \(k^2(k+p)^2\) this gives \(+Y(k+p)^2\); the original profiled contact on \(k+p\) stays in heat. Average the two routings to write this as \(Y[k^2+(k+p)^2]/2\). The fermion determinant contributes \(+\tfrac14\operatorname{Tr}(P U P U)\). The two cyclic chiral orderings and the physical spin trace \(\operatorname{tr}(P_L\not k P_R\not\ell)=2\bar k\cdot\bar\ell\) cancel the \(1/4\), and the two fermion covariance phases give the minus. With \(\ell=k+p\) the numerator is \(-Y\bar k\cdot(\bar k+p)\). Consequently the complete numerator is \(Yp^2/2\) in four dimensions and \(Y(p^2/2+\hat k^2)\) in sterile DR.

For the last residue \(d=4-2\eta\), shift by a physical Feynman parameter. The full-dimensional angular tensor contributes \((d-4)/d\); radial integration by parts gives \(d/2\) times the massive one-denominator tadpole. With \(\Delta=x(1-x)p^2\), its pole is \(-\Delta/[(4\pi)^2\eta]\). The evanescent factor leaves \(p^2/[6(4\pi)^2]\), with no infrared pole at generic \(p\). Thus
\[
 Z_F=Z_\psi=\tfrac12\hbar Y I_{11},\qquad
 Z_\phi^{\rm HK}=Z_F^{\rm HK},\qquad
 Z_\phi^{\rm DR}-Z_F^{\rm DR}=\frac{\hbar Y}{6(4\pi)^2}.
\]
The same bubble subtraction must be used for all three within each regulator. Heat power terms cancel in the **summed** scalar numerator without dropping the auxiliary cutoff. The relative scalar Ward mismatch is purely the sterile hatted fermion term in DR.

## 3. Rigid quadratic restoration and alternatives

The retained-auxiliary rigid variations are the free linear ones at this coupling degree. The potential has no \(\xi\)-dependent antifield interaction, so no one-loop ordinary rigid-antifield primitive can occur: an exterior free vertex has only one remaining internal leg, hence is a bridge. Integrating out \(F\) would move this information into equations of motion and interaction vertices; that has not been done. The local \(\xi F\bar\Psi\) Ward projection therefore holds without a finite shift at pure \(y\bar y\) in both regulators. To also restore \(\xi\Psi\bar\phi\), one may hold the transformations, \(Z_F,Z_\psi\), and all canonical coordinates fixed and subtract \(\hbar Y/[6(4\pi)^2]\) from \(Z_\phi\) in DR. No pure-\(y\bar y\) relative shift is needed in heat. This is a particular representative; keeping the scalar kinetic term fixed and adjusting the corresponding rigid antifield term would be different coordinates.

## 4. Direct Abelian sterile \(g\,y\bar y\) defect on the exterior scalar current

Let \(e_i\) be Abelian charges, so \(y_{ijk}\ne0\) requires \(e_i+e_j+e_k=0\). For an exterior diagonal flavor define \(Y_i=Y_{i\bar i}\) and \(T_i=\sum_{j,k}|y_{ijk}|^2 e_j=-e_iY_i/2\) by symmetry in the two internal flavors. Use exterior \(c(p),\bar\phi_i(q),\phi_i(-p-q)\). The only bare DR gauge defect in this degree is the sterile fermion kinetic mixing. The two \(W\) Yukawa vertices each supply an exterior scalar; a scalar–auxiliary bubble cannot accept the sterile leg. There is no competing Abelian ghost primitive. It is not necessary to infer a gauge-restoring coefficient from the scalar kinetic restoration above.

Vary the ordinary \(+\tfrac14\operatorname{Tr}(P U P U)\) in its two propagator positions. Cyclicity combines the two terms into \(+\tfrac12\operatorname{Tr}(P U P_\Delta U)\), where the physical sterile insertion is \(P_\Delta=+g\hat k^2 T\not p\,C_d^{-1}/[k^2(k-p)^2]\) with \(T=e_j(P_L-P_R)\) on the active charge eigenstate. In the orientation with exterior \(\bar\phi\) on the active left, the projected block is \(U_R\) rather than \(U_L\); hence the generator gives \(-e_j\). Both \(U\)'s have a minus sign, the ordinary propagator has phase \(-i\), and the chiral trace has factor 2. The other cyclic orientation reverses both the active chiral charge and the spectator momentum after \(k\mapsto p-k\). Therefore the numerator summed over both orders, in the same positive ghost-first convention as the [gauge-Yukawa control](exterior-scalar-gauge-breaking.md), is
\[
    +2ig\,T_i\,\hat k^2 (k+q)\cdot p
\]
with denominator \(k^2(k-p)^2(k+q)^2\). The simplex spectator mean is \(p/3+2q/3\), and the normalized hatted radial residue is \(-1/[2(4\pi)^2]\). The resulting local insertion is
\[
 -\,\frac{i\hbar g}{3(4\pi)^2}T_i\,c\, p\cdot(p+2q)\bar\phi_i\phi_i
 =+\frac{i\hbar g e_iY_i}{6(4\pi)^2}c\,p\cdot(p+2q)\bar\phi_i\phi_i .
\]
The second form remains valid even for a neutral exterior flavor, when \(T_i=0\), without division by its charge.

As an independent mixed-jet check, the active dimensionally regulated fermion spin covariance derivative differs from its gauge endpoint reference by \(-\hat k^2\gamma_\nu/u^2\) for a unit momentum shift (\(u=k^2\)). In the scalar loop the two effective shifts on \(k,\ell=k+q\) are \(-g e_j,+g e_k\), respectively; their difference is \(g e_i\) as required by the external charge. The active-\(k\) response contributes \(-g e_j |y_{ijk}|^2\hat k^2 \ell_\nu/(u^2\ell^2)\) relative to the stripped scalar vector. Its \(q_\nu\) jet gives \(-g e_j|y_{ijk}|^2(d-4)/(d+2)\) times the DR radial pole, or \(+g e_j|y_{ijk}|^2/3\). Reversing the routing gives \(+g e_k|y_{ijk}|^2/3\) on the other line. Their sum is \(-g e_iY_i q_\nu/3\) in units \((4\pi)^{-2}\), which, against the tree \(-2g e_i q_\nu\), confirms the relative \(+Y_i/6\) defect.

At fixed kinetic normalization the gauge-restoring current shift is \(-\hbar Y_i/[6(4\pi)^2]\) relative to tree. If one **also** chooses the scalar kinetic shift in section 3, add its own covariant completion to the current (another \(-\hbar Y_i/[6(4\pi)^2]\)); a covariant kinetic counterterm alone cannot cancel a gauge defect. This result closes only the stated DR mixed scalar projection. The heat analogue, the exterior matter fermion mixed row, and the coupled superpotential-dependent nonlinear rigid/composite terms are separate.

[Replay](replay-superpotential-quadratic.js) checks the signed auxiliary/fermion reduction, simplex residue and the charged routing/trace consistency for a nontrivial invariant cubic.

[The subsequent mixed-current calculation](superpotential-mixed-currents.md) derives the heat analogue and the mixed exterior Majorana projection in both schemes.
