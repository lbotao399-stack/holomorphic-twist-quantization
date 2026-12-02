# Massless chiral matter in the ordinary \(V\Lambda\Lambda\) vertex

Compute the ordinary matter-cycle part at order \(\hbar g^3\), with the vector multiplet off shell, no exterior matter, one physical vector and two Majorana gauginos. Work at generic external momenta before extracting the degree-zero jet. The auxiliary \(D\) and multiplier \(B'\) are not eliminated. Compare original-edge Costello cutoff with uniform \(\overline{\rm MS}\) BMHV in the same coordinates. We distinguish the **sterile-partner** continuation used for arbitrary complex representations in [the manuscript](../../article_current/sec3_dr_oneloop.tex) from the fixed-frame **single-Majorana** continuation used in the [matter vector-polarization check](matter-chiral-vector-polarization.md). They agree in the four-dimensional physical limit before UV subtraction; their *raw finite* local coefficients need not agree. Neither is a standalone restored complex.

Let \(t^a\) be Hermitian matter generators with \([t^a,t^b]=if_{abj}t^j\). Use \(\nabla=\partial+ig V^a t^a\) on the left-handed matter representation, so \(i t^b_{\rm ad}=T^b\) with \((T^b)^{ac}=-f_{abc}\). This fixes the signs of **odd** gauge vertices; the earlier two-vector matter check is insensitive to simultaneous sign reversal of both matter vector couplings. Write \(B=\bar\gamma_\rho\) for the exterior vector, \(P_\pm\) for the two chiral projectors (below denoted \(P_{L,R}\)), \(h=d-4=-2\eta\), and \(T^{ab}=\operatorname{tr}(t^a t^b)\). Define
\[
 C_o=\operatorname{tr}(t^a t^b t^c),\quad C_r=\operatorname{tr}(t^c t^b t^a),\quad
 X_o=\operatorname{tr}(t^a(t^b)^Tt^c),\quad X_r=\operatorname{tr}(t^c(t^b)^Tt^a),
\]
where \(a,c\) label the ordered exterior gauginos and \(b\) the vector. The symbols \(C_o,C_r\) are color traces, not the spinor charge-conjugation matrix \(C_d\). Put \(\mathcal G^{b}_{ac}=i(C_o-C_r)=-f_{bcj}T^{aj}\). For a simple factor with \(T^{aj}=I_R\delta^{aj}\) this is \(I_R(T^b)^{ac}\) in the normalization of the pure gauge action.

## 1. Primitive census and Majorana normalization

With exterior \(\Lambda^a,\Lambda^c\) each gaugino must be supplied by its own ordinary gauge Yukawa \(V_{\Lambda\Psi\phi}\). Each such vertex has one interior scalar and one interior matter fermion. The exterior vector arrives either on the complex scalar or on the matter fermion, giving exactly two triangles. A quartic vertex cannot provide the two exterior gauginos, and a cubic that supplies both would have a bridge. There is no matter-superpotential contribution at this field degree: neither Yukawa on the two exterior gauginos can be a superpotential vertex, and the third vertex must couple the exterior vector. No scalar seagull can supply the sole exterior vector and the required degree. This claim is for massless matter at the zero matter background; separate masses, linear shifts and other exterior sectors are not evaluated here.

In the mixed quadratic use \(\Lambda^T U\Psi,\ U=C_dY\), with the two scalar-dependent pieces of \(Y\) from the [quadratic matter calculation](matter-quadratic-rigid-ward.md):
\[
 Y^a_L=-i\sqrt{2}g\,\bar\phi_j(t^a)_{ji}P_L,\qquad
 Y^a_R=+i\sqrt{2}g\,(t^a)_{i l}\phi^l P_R .
\]
The integrated Majorana Hessian on the exterior gaugino is \(U P_\Psi U^T\), with \(P_\Psi=-i\not k C_d^{-1}/k^2\) in the single-Majorana continuation. In the sterile prescription the physical \(\Psi\Psi\) covariance has \(\bar{\not k}\) instead of \(\not k\), but still the full \(k^2\) denominator; the \(\Psi Z\) hatted covariance cannot enter a graph with no sterile interaction vertex. The quadratic effective action is half this skew Hessian. With two distinguished exterior gauginos the other assignment is its skew transpose and cancels the half exactly as at tree level. The nonzero scalar pairings are \(Y_L^a,Y_R^c\) and \(Y_R^a,Y_L^c\); each supplies \(2g^2\) and \(\widetilde Y=C_d^{-1}Y^T C_d\) transposes the flavor indices without flipping the chiral projectors. There is no closed Majorana determinant trace in these diagrams.

## 2. Vector on the fermion current

The ordinary fermion action insertion is \(A_V=C_d i g B(t^b P_L-(t^b)^T P_R)\). In the Schur complement replace \(P_\Psi\) by \(-P_\Psi A_V P_\Psi\), retaining the left and right original cutoff profiles. The product in the Hessian is \(-i g C_d Y\not k\,B(t^b P_L-(t^b)^T P_R)(\not k-\not p)\widetilde Y\), apart from its two scalar fermion denominators. Here \(p\) is the exterior vector momentum. For example with \(q,p,-q-p\) at \(x,y,z\), use fermion phases \(e^{ik(x-y)},e^{i(k-p)(y-z)}\), and for \(Y_L(x),Y_R(z)\) the scalar covariance \(\langle\phi(z)\bar\phi(x)\rangle\) with phase \(e^{i(k+q)(z-x)}\). The opposite scalar order uses the reversed orientation. Thus the two hatted slashes share the same hat projection and all three scalar denominators have their original momentum shifts.

Retain the rightmost chirality in the spin chain. The flavor and angular table (omitting the overall prefactor \(-2i g^3 C_d\)) is
\[
\begin{array}{c|cc|c}
\text{internal numerator slashes} &Y_L^a,Y_R^c & Y_R^a,Y_L^c & \text{angular spin factor, divided by }k^2\\ \hline
\text{both barred}& C_o P_R &-C_r P_L& -2B/d\\
\text{both hatted}&-X_o P_R & X_r P_L & -hB/d .
\end{array}
\]
For the first row each barred slash and \(B\) flips chirality, so the selected central projector agrees with the left Yukawa projector. For the hat row each hatted slash preserves chirality and \(B\) flips it, so the central projector is the opposite one. Its sign follows from the right generator \(-(t^b)^T\), not an extra fermion-loop sign. A single hat averages to zero. The averages follow from \(\sum_{\alpha=1}^4\bar\gamma_\alpha B\bar\gamma_\alpha=-2B\) with the full-dimensional \(1/d\), and \(\hat{\not k}B\hat{\not k}=-\hat k^2B\), \(\langle\hat k^2\rangle=k^2 h/d\). Hence the ordered relative angular coefficient, after \(g^3 C_d B\) is removed, is
\[
 U_F=\frac{4i}{d}(C_o P_R-C_r P_L)
          -\frac{2 i h}{d}(X_oP_R-X_rP_L).
\]
The second term is present only for the fixed-frame single-Majorana completion.

## 3. Vector on the scalar current

The complex-scalar kinetic block is \(-\nabla^2\), so its ordinary left action insertion at row/column scalar momenta \(\ell_1,\ell_2\) is \(+g(\ell_1+\ell_2)_\rho t^b\). Insert it with the minus of the covariance derivative, \(-G M_V G\). For the \(Y_L(x),Y_R(z)\) pairing, with a fermion phase \(e^{ik(x-z)}\), the two ordinary scalar phases are \(e^{i(k+q+p)(z-y)}\) and \(e^{i(k+q)(y-x)}\); the two momenta coincide with \(+k\) in the zeroth jet. This gives \(-2g k_\rho t^b\). The flavor contraction is \(\operatorname{tr}(t^a t^c t^b)=C_r\). In the reversed scalar orientation \(Y_R(x),Y_L(z)\) both scalar momenta are \(-k\) at the jet, so the insertion is \(+2g k_\rho t^b\) and the trace is \(C_o\). Both pairings require \(\bar{\not k}\) on the sole fermion line (opposite exterior chiralities); this is true also when the bare \(\Psi\Psi\) propagator contains hats. The Schur phase \(+i\) and \(\langle k_\rho \bar{\not k}\rangle=k^2B/d\) therefore give
\[
 U_S=-\frac{4i}{d}(C_r P_R-C_o P_L).
\]
The sign reversal between the two scalar orientations is essential. The charge-symmetric traces cancel on adding the barred fermion row, before any assumption about the representation or anomaly cancellation.

## 4. Radial pole, finite coefficients and checks

The sum of the two barred contributions is \(4\mathcal G^b_{ac}/d\) times the identity on chiral indices. Each triangle has three original proper-time profiles; neither a numerator identity nor the hatted tensor permits replacing these by two. The finite-\(L\) ordinary heat jet, minimally subtracted, is \(\mathcal G^b_{ac}\mathcal L_3\). The uniform DR pole residue is \(\mathcal G^b_{ac}\) in both continuations, as an IR-masked radial extraction gives \(1/\eta\). The higher jet of the integrand is UV integrable and common in four dimensions at generic Euclidean momenta. At \(L=\infty\) the scalar finite heat-minus-DR mismatch at unit residue is \(-H_3\), \(H_3=\gamma_E+1+\log3\).

Here \(4/d=1+\eta/2+O(\eta^2)\) and \(h/d=-\eta/2+O(\eta^2)\). The finite difference, with \(\hbar g^3 C_d B/(4\pi)^2\) stripped from the ordered Hessian, is therefore
\[
 \begin{aligned}
 (\mathrm{HK}-\mathrm{DR})_{\mathrm{sterile}} &=
         -(H_3+\tfrac12)\mathcal G^b_{ac},\\
 (\mathrm{HK}-\mathrm{DR})_{\mathrm{single}} &=
         -(H_3+\tfrac12)\mathcal G^b_{ac}-i(X_oP_R-X_rP_L).
 \end{aligned}
\]
For a real generator frame \((t^b)^T=-t^b\), the latter two evanescent pieces cancel: \(C_r=-C_o\), \(X_o=-C_o\), \(X_r=-C_r\), and the result is \(-H_3\mathcal G^b_{ac}\). This is the ordinary real-Majorana continuation with vectorlike kinetic and current couplings on the physical representations. In a general fixed complex frame the raw extra tensor is allowed to be frame dependent, and is not itself a gauge anomaly or a physical coupling. The [frame transport](abelian-fi-majorana-frame.md) must be respected when comparing single-Majorana calculations. In a diagonal Abelian charge basis the covariant commutator contribution vanishes and the possible hat trace reduces to the charge-cubic trace, zero in an anomaly-free collection. This is an explicit check, not an assumption that the hat term is always zero.

The real and sterile numbers furnish independent checks on matter restoration. On a simple factor the common kinetic comparison is \(-K I_R\), \(K=H_2\), while there is no ordinary matter primitive in the exterior pure gauge or gaugino BRST antifield vertices of this row. Thus for the same fixed-coordinate gauge–kinetic projection, the ordinary matter residual divided by \(I_R\) is \(K-H_3-\tfrac12\) in the sterile prescription, and \(K-H_3\) in the real full-dimensional Majorana prescription. The graph calculation does not impose equality by covariance. Finite local restoration and the remaining pure and matter-exterior Ward terms must be matched separately.

The [replay](replay-matter-vector-gaugino.js) checks the chirality flow, barred/hatted angular sums, vector-current signs and trace identities.

[The independent sterile BRST defect calculation](sterile-matter-gauge-breaking-gaugino.md) verifies the local finite half and fixes the projected DR restoring sign.
