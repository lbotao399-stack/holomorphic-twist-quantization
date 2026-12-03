# Outgoing curvature source into a physical scalar and Majorana fermion

Compute the **ordinary outgoing** part \(R_1(s_\xi O_F)\) for the [finite-transfer curvature source](curvature-squared-local-scalar-source.md), not a direct insertion of the Ward defect. Take \(O_F=F^a_{MN}F^{a,MN}/4\), one chiral constant rigid ghost, and physical exterior \(\bar\phi(p),\Psi_L(q),J_F(-p-q)\) in an anomaly-free massless gauge theory. The two matter interactions used here are the ordinary gauge Yukawa and gauge currents; no superpotential interaction occurs at this \(g^2\) term. Keep \(D,B',F\), and use the same canonical standard gauge, original-edge heat with upper time infinity at fixed physical momenta, and **barred BMHV avatar** \(P_d\) of the four-dimensional \(s_\xi O_F\). The literal \(d\)-dimensional variation of the full curvature source, \(\{S_d,O_{F,d}\}_d\), can differ from \(P_d\) by a marked evanescent insertion. It is not included in the outgoing ordinary value below. Denote by \(H_n=\gamma_E+1+\log n\) the common radial constants, \(C_R>0\) the matter Casimir, and by \(\rho=p+q\).

## 1. Signs, bar convention, and primitive diagrams

Use the charge-conjugation row of the [manuscript](../../article_current/appendix_conventions.tex): \(\bar\xi^a=\xi_b\varepsilon^{ba}=-\xi^a\), and likewise \(\bar\Lambda^a=-\lambda^a\) on the upper physical block. With \(\gamma^\mu_{L,R}=i\sigma^\mu\) in that block,
\[
 s_\xi V_\mu=-i\bar\xi\bar\gamma_\mu\Lambda,\qquad
 s_\xi\phi=-i\sqrt2\,\xi^a\psi_a=+i\sqrt2\,\bar\xi\Psi_L .
\]
In particular the printed chiral Yukawa \(-i\sqrt2 g\,\bar\phi\,t^a\lambda^{a\,\mathrm{spin}}\psi_{\mathrm{spin}}\) becomes **\(+i\sqrt2 g\)** times \(\bar\phi\,\bar\Lambda t^aP_L\Psi\) when the row is written \(\bar\Lambda=\Lambda^TC_d\). The minus in \(\bar\Lambda^a=-\lambda^a\) matters here because there is a single Yukawa. Two-Yukawa products are unchanged by simultaneously reversing the two Yukawa sign labels.

The quadratic marked Hessian with the vector momentum \(a\) and the gaugino momentum \(b\), both incoming to the mark, is \(-iK_{\mu\nu}(\bar a,\bar b)\bar\xi\bar\gamma^\nu\Lambda\) on its \(V_\mu\) slot, where \(K_{\mu\nu}(a,b)=-a\cdot b\,\delta_{\mu\nu}+b_\mu a_\nu\). All indices of \(K\) in this avatar are barred. A mixed \(VD\) propagator ending at the vector slot is killed by its contracted momentum. A primitive with the cubic marked vertex and one ordinary cubic would need an exterior matter field at the mark, which has only vector-multiplet fields. The two allowed quadratic-mark triangles are a scalar current plus gauge Yukawa or a matter-fermion current plus gauge Yukawa. No superpotential or ghost vertex can attach to both marked vector-multiplet species in this census.

Write \(k\) for the ordinary spectator between the two external matter vertices, \(a=k+p,b=q-k\), and use \(P=\not p,\ Q=\not q,\ K=\bar{\not k},\ A=\bar{\not a},\ B=\bar{\not b}\) for the indicated spinor matrices. The first triangle has the vector mark slot on \(a\) and gaugino slot on \(b\); the second interchanges them. Order the exterior Grassmann source to the left and the exterior Majorana spinor at the right. The connected three-vertex coefficient in the effective action is plus, with no extra orientation factor at the open spinor end. In the scalar-current triangle the phases in mark, gaugino covariance and Yukawa are \((-i)(-i)(+i)=-i\), opposite to the stripped \(+i\sqrt2\bar\xi\Psi_L\). The scalar current momentum is \(k-p\), which becomes \(-2p\) against \(K_{\mu\nu}(\bar a,\bar b)\). In the fermion-current triangle the ordered phases are mark, gaugino, Yukawa, matter covariance, matter current, giving \((-i)(-i)(+i)(-i)(+i)=-i\), again opposite to the stripped transformation. A gaugino hat in the marked chain is killed by the barred \(\gamma^\nu\) and \(P_L\), and the sterile physical matter covariance is already barred. Propagator denominators are full-dimensional, and never replaced by barred squares.

For clarity define two intermediate numerators \(N_S,N_F\) with the common **overall minus held outside**, so the marked amplitude in units \(+i\sqrt2\hbar g^2 C_R\) is \(-\bar\xi(N_S+N_F)\Psi_L/[k^2a^2b^2]\). They are
\[
 \begin{aligned}
 N_S&=2(\bar a\cdot\bar b)PB-2(p\cdot\bar b)AB,\\
 N_F&=-4(\bar a\cdot\bar b)(\bar a\cdot\bar k)+BAKA .
 \end{aligned}
\]
For \(N_F\), the scalar term uses \(\sum_{\mu=1}^4\bar\gamma_\mu A K\bar\gamma^\mu=4\,\bar a\cdot\bar k\); the second term uses \(a_\mu b_\nu\) in the interchanged mark, so the rightmost matrix is \(A\), not \(B\). In heat the entire expression carries the three profiles on \(k,a,b\), even in reduced numerator terms. The two finite-momentum integrands above also define the ordinary nonlocal outgoing kernels.

## 2. Explicit second-order UV jets

Set \(u=k^2,\ v=\bar k^2,\ x=\bar k\cdot p,\ y=\bar k\cdot q,\ z=p\cdot q\). For \(N=N_S+N_F\), omit terms of exterior degree above two. Direct multiplication gives
\[
\begin{aligned}
 N_0={}&3v^2,\\
 N_1={}&6vx-4vy-2vKP+2vPK+vQK,\\
 N_2={}&4x^2-4xy-2vz+vp^2-2xKP-2yPK+2xKQ+2vQP-2vPQ .
\end{aligned}
\]
The denominator expansion relative to \(u^{-3}\) is
\[
 1-2(x-y)/u-(p^2+q^2)/u+4(x^2+y^2-xy)/u^2.
\]
With the minus still outside, the \(d\)-dimensional angular coefficient \(U(d)\) of the logarithmic \(u^{-2}\) jet is consequently
\[
 \begin{split}
 U(d)={}&\frac{6p^2-12z+8(QP-PQ)}d
 -\frac{12}{d(d+2)}\mathcal A\\
 &-\frac{72(p^2+q^2)}{d(d+2)}
 +\frac{576(p^2+q^2-z)}{d(d+2)(d+4)},\\
 \mathcal A={}&6p^2+3q^2-10z+3QP-2PQ .
 \end{split}
\]
Here \(v^2\) has mean \(24u^2/[d(d+2)]\), \(v\bar k_\mu\bar k_\nu\) has mean \(6u^2\bar\delta_{\mu\nu}/[d(d+2)]\), and \(v^2\bar k_\mu\bar k_\nu\) has mean \(48u^3\bar\delta_{\mu\nu}/[d(d+2)(d+4)]\). The resulting checks are
\[
 U(4)=-\frac32(p^2+q^2+PQ),\qquad
 2U'(4)=p^2+\frac12q^2+\frac{13}{12}z-\frac1{12}PQ.
\]
Using \(d=4\) earlier would lose the \(2U'(4)\) term. As a pole cross-check in these signs, the **actual** outgoing pole \(-U(4)\) agrees with the incoming scalar variation \(+\tfrac32(p^2+q^2)\) up to a term \(+\tfrac32 P Q\) with the exterior free fermion equation on the right. This checks the overall odd-source convention but does not discard that term from the off-shell map.

In four-dimensional heat the profile is
\[
 e^{-3\varepsilon u}
 \left[1-2\varepsilon(x-y)-\varepsilon(p^2+q^2)
            +2\varepsilon^2(x-y)^2\right]
\]
through the displayed exterior degree. The \(N_1\) derivative contribution, the \(N_0\) derivative times the first denominator term, and the two \(N_0\) second-profile contributions must all be kept. Their finite sum, with the minus still outside, is
\[
 D_h=-\frac{\mathcal A}{6}-2z+
                    \frac{p^2+q^2-2z}{6}
     =-\frac56p^2-\frac13q^2-\frac53 z+\frac56 PQ.
\]
For example using the radial measure \(u\,du/(4\pi)^2\) gives \(\varepsilon\int e^{-3\varepsilon u}du=1/3\) and \(\varepsilon^2\int u e^{-3\varepsilon u}du=1/9\). The raw zeroth-degree heat term, with the overall sign restored, is \(-1/[(4\pi)^2\varepsilon]\); subtract it separately with zero finite relevant term, as compared to a scaleless DR power term. At fixed nonexceptional momenta the large-\(|k|\) remainder after the degree-two local jet is uniformly UV integrable in the difference of prescriptions. The compact-region differences vanish when cutoffs are removed, since the simple massless singularities are separated. These local jets determine the finite scheme difference without setting external momenta to zero in the original massless diagrams.

## 3. Finite outgoing source map and comparison with the incoming derivative row

Restoring the overall sign, the ordinary outgoing heat-minus-barred-DR finite polynomial, relative to \(+i\sqrt2\bar\xi\Psi_L\) and in units \(\hbar g^2 C_R/(4\pi)^2\), is \(-[2U'(4)+D_h-H_3 U(4)]\), i.e.
\[
  -\left(\frac16+\frac32H_3\right)(p^2+q^2)
     +\frac7{12}\,p\cdot q
     -\left(\frac34+\frac32H_3\right)\not p\not q .
\]
In the local basis \(\rho^2,\ p\cdot q,\ \not p\not q\), the \(\rho^2\) coefficient is \(-1/6-3H_3/2\). The independently determined incoming-side \((- \Box J_F)\bar\phi s_\xi\phi\) coefficient is \(17/8-3H_2/2\). Thus the **incoming minus outgoing ordinary** source contribution in this projection is
\[
   \frac{55}{24}+\frac32\log(3/2)
\]
in the same units and at fixed tree field coordinates. The subtraction sign is stated explicitly so it can be inserted in either convention for the source-map commutator. This is the ordinary source-normalization part, **not** the direct BMHV evanescent source insertion, the bulk Ward sewing, the Costello cut sum, or a value of \(s_1 O_F\) on cohomology. A different literal DR outgoing avatar can shift the separate outgoing value.

[Replay](replay-curvature-squared-outgoing-source.js) evaluates the angular jets with the signed Clifford product and full-dimensional spherical moments, and independently checks the derivative of the DR jet.

[The independent literal BMHV insertion](curvature-squared-evanescent-matter-source.md) computes the hatted avatar change. It belongs either in the literal outgoing comparison or as a separate marked defect, not both.
