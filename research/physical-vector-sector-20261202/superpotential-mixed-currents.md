# Mixed superpotential gauge breaking on the scalar and Majorana currents

Compute \(c\,\bar\phi_i\phi_i\) and \(c\,\Psi_i\Psi_i\) at \(\hbar g\,y\bar y\) for massless Abelian matter, invariant cubic \(W=y_{ijk}\phi^i\phi^j\phi^k/6\), and fixed charged flavor \(i\). The potential and ordinary quadratic graphs are normalized in [the previous calculation](superpotential-quadratic-ward.md); \(F,\bar F,D,B'\) remain independent. Let \(Y_i=\sum_{j,k}|y_{ijk}|^2\) and \(T_i=\sum_{j,k}|y_{ijk}|^2 e_j=-e_iY_i/2\) for Abelian charges \(e_i\), using \(e_i+e_j+e_k=0\) on each allowed triple. We give the relative coefficients in units \(\hbar/(4\pi)^2\) of each tree gauge-current Hessian, with the positive ghost variation ordering as before. At \(e_i=0\) the underlying tensors vanish without dividing by \(e_i\).

## 1. The mixed sterile insertion on the exterior Majorana pair

At this degree the only ordinary Majorana self-energy bubble consists of a physical matter fermion and scalar coupled by the two cubic potential Yukawas. The current can be put on the scalar or split the fermion, but only the latter can receive the **sterile** mixing defect in DR. There is no \(F\Psi\Psi\) vertex, interacting Abelian ghost, or source loop through the matter antifield in this projection.

Write \(J=P_L-P_R\), \(C_d\) for charge conjugation, and \(P_\Delta=+g\hat k^2 e_j J\not p\,C_d^{-1}/[k^2(k-p)^2]\) for the actual positive sterile insertion on the active flavor \(j\), derived by varying the hatted off-diagonal kinetic term (ghost momentum \(p\)). The ordered Schur derivative with one exterior spinor at each superpotential Yukawa is \(+U P_\Delta U^T\), where \(U_L=-C_d(y\cdot\phi)P_L\) and \(U_R=-C_d(\bar y\cdot\bar\phi)P_R\) are skew. The \(LR\) contraction gives \(-g T_i C_d\not p P_R\hat k^2\), and the \(RL\) contraction gives \(+g T_i C_d\not p P_L\hat k^2\), including the signs of the central \(J\) and the transpose. They add to \(+g T_i C_d\not p J\hat k^2\) divided by the three ordinary denominators. There is no extra closed-loop sign or exterior Majorana half. Physical momentum shifts do not affect the hatted radial integral; its finite residue is \(-1/[2(4\pi)^2]\) in the normalized simplex average. The positive insertion is therefore \(-\hbar g T_i c C_d\not p J/[2(4\pi)^2]\). The tree current \(ig e_i C_d\gamma_\nu J V_\nu\) varies to \(+g e_i c C_d\not p J\); the normalized BMHV defect is **\(+Y_i/4\)**. Independently, the dimensional covariance endpoint mismatch is \(-g e_j\hat k^2\gamma_\nu/u^2\) in the active chiral propagator (\(u=k^2\)); multiplying the scalar spectator and using the same hatted angular residue gives the same right-block coefficient.

For exterior scalars the direct sterile determinant gave the **\(+Y_i/6\)** defect, with the independent two-charge routing check in [the earlier mixed calculation](superpotential-quadratic-ward.md). The difference between \(1/6\) and \(1/4\) arises from the momentum in the scalar closed-fermion trace and its simplex average; it is not an anomaly difference.

## 2. Cutoff Ward subtraction for the Majorana pair

Use \(G=1/u,\ S_\lambda=k_\lambda/u,\ h=h(u)=e^{-\varepsilon u}-e^{-Lu}\), and set \(A=h^2-h\), \(M=A/u^2+h'/u\). A prime means \(d/du\). At finite generic momenta the true split response multiplies the unregulated endpoint difference by the two actual edge profiles. An equivariant endpoint reference instead transforms the endpoints of \(hG\) or \(hS\), without splitting the profile. Summing these reference variations cancels the external transformations of the same bubble because each potential Yukawa intertwines its three charges. There is no derivative on the potential vertex. The active first-jet differences per unit momentum shift are
\[
 D^G_\nu=-2k_\nu M,\qquad
 D^S_{\lambda\nu}=A\delta_{\lambda\nu}/u-2k_\lambda k_\nu M .
\]
These follow by subtracting \(\partial(hP)\) from \(h^2\partial P\) separately on the active scalar or fermion.

For the right chiral block route the ordinary active matter fermion by \(k\) in \(e^{ik(x-z)}\), and the scalar from \(\phi(x)\) to \(\bar\phi(z)\) by momentum \(\ell=p_{\rm ext}-k\). For \(Y_L\) at \(x\) the two actual oriented charges are \(+e_j,+e_k\) on the active fermion and scalar, respectively, with \(e_j+e_k=-e_i\). At the local jet \(\ell=-k\), \(D^G_\nu(\ell)=-D^G_\nu(k)\). After summing loop flavors both weights equal \(T_i\), while the reverse chiral block reverses the exterior generator. The signed Schur factor in the right block is \(+i\hbar g T_i C_d\) times the spin tensor in this order:
\[
 (hG)D^S_{\lambda\nu}-(hS_\lambda)D^G_\nu
  =h A\delta_{\lambda\nu}/u^2.
\]
Both the \(h'\) terms and the \(k_\lambda k_\nu\) terms cancel pointwise. With radial measure \(u\,du/(4\pi)^2\), this gives
\[
 J_h=\int_0^\infty(h^3-h^2)\,\frac{du}{u},
 \qquad -T_i J_h/e_i=Y_i J_h/2
\]
relative to the tree **right** block \(-ig e_i C_d\gamma_\nu P_R\). At fixed generic exterior momenta after regulator removal \(J_h=\log(2/3)\). This result is different from the \(g^3\) pure gauge-Yukawa family and depends essentially on gauging the charged scalar spectator of the potential loop.

## 3. Cutoff Ward subtraction for the scalar pair

Take exterior \(c(p),\bar\phi_i(q),\phi_i(-p-q)\). The ordinary superpotential scalar self-energy has (a) the \(F\)-scalar bubble and (b) the closed physical matter-fermion bubble. The only ordinary \(V\) insertion in (a) splits the scalar; the unprofiled auxiliary inverse has no vector vertex, and no scalar seagull is present at this family of vertices. Both fermion lines of (b) can split. The equivariant endpoint reference has an additional \(F\) **profile** variation: the unregulated \(\delta\)-function covariance is invariant at coincident endpoints, but \(-h\) spreads the endpoints, which rotate separately. Ignoring this reference term would incorrectly remove part of the one-loop restoration. All seagulls or gauge-fixing interaction vertices have different coupling degree and do not enter this computation.

For the pure-gauge first ghost jet route \(k\) from the \(\bar\phi_i\) vertex toward \(\phi_i\) and \(\ell=k+q\) in the opposite spectator orientation. The effective shifts on the two charged internal momenta are \(-g e_j,+g e_k\). The relation of their difference to \(g e_i\) checks the endpoint cancellation against the external scalar variations. In the scalar–auxiliary bubble the ordinary signed amplitude has \(+|y_{ijk}|^2G_h(k)h(\ell^2)\) with \(G_h=hG\). In the fermion loop it is \(-|y_{ijk}|^2 S_{h,\lambda}(k)S_{h,\lambda}(\ell)\), including both chiral orders and the determinant factor. Reflect the active-\(\ell\) terms by \(k\mapsto-k-q\) to use a common active momentum. The scalar kinetic difference, the auxiliary profile difference, and the two fermion shifts give, in order and after stripping \(g T_i\),
\[
    2h(\ell^2) k_\nu M
    +2B(\ell^2) k_\nu h'
    +2B(\ell^2)\big[A\ell_\nu/u-2 k_\nu(k\cdot\ell)M\big],
       \qquad B(u)=h(u)/u.
\]
For the auxiliary term the actual derivative is zero and the reference derivative of \(h(\ell^2)\) is \(2\ell_\nu h'(\ell^2)\), with an overall subtraction. For the two fermion shifts the reflection reverses the odd spectator slash, so both active terms carry the same sign after the charge reversal. These are differences of the actual ordinary response and a profiled endpoint variation, not coefficients inferred from the scalar kinetic Ward identity.

Take the linear \(q\) part after the exterior ghost derivative \(-ip_\nu\). Angular averaging with \(\langle k_\mu k_\nu\rangle=u\delta_{\mu\nu}/4\) gives
\[
 u h'M+u B'h'+(2A/u-uM)B+(A-2u^2 M)B'
      =2h A/u^2 .
\]
The equality follows by substituting \(B'=h'/u-h/u^2,\ M=A/u^2+h'/u\); the separately nonzero \(A h',h h'\) and \((h')^2\) terms cancel, including the term from the profiled \(F\). Comparing the resulting \(2gT_i J_h q_\nu\) with the tree \(-2g e_i q_\nu\) again gives **\(Y_i J_h/2\)**. Reversal of the scalar labels reverses the current; the Lorentz-scalar ghost defect is therefore the coefficient of \(p\cdot(p+2q)\), not an independent \(p^2\) polynomial.

The jet calculations in sections 2–3 apply at fixed nonexceptional momenta, not only at the formal zero-momentum Taylor point. To extract the local part, expand the exact finite-momentum endpoint difference on a large-\(|k|\) tail. The required first or second exterior Taylor polynomial leaves a remainder bounded by \(C|k|^{-5}\) because each derivative of \(h\) gains a power of \(|k|^{-1}\) there, uniformly in the cutoffs. The exact reference equals the actual unregulated Ward response at all momenta; the tail remainder tends to zero by domination. On a compact locus separated free singularities are locally integrable and the exact difference tends to zero. With \(L=\infty\) the radial jet on the omitted finite interval vanishes with \(\varepsilon\); with the infrared proper-time cutoff removed last at fixed momenta, use the preceding compact bound and exponential decay of lower profiles on the tail. Thus \(J_h\) here is \(\log(2/3)\) from the UV packet. Taking the Taylor limit first at finite \(L\) instead gives \(-\log2\) when \(\varepsilon\downarrow0\), not the counterterm at generic momenta.

## 4. Local restoring coefficients

Holding the remaining kinetic and antifield terms fixed, the **relative cubic current shifts** in units \(\hbar Y_i/(4\pi)^2\) are
\[
\begin{array}{c|cc}
 &\text{sterile BMHV}&\text{original-edge heat}\\ \hline
 V\bar\phi_i\phi_i &-1/6&+\tfrac12\log(3/2)\\
 V\Psi_i\Psi_i &-1/4&+\tfrac12\log(3/2).
\end{array}
\]
If the pure-\(Y_i\) DR scalar kinetic shift is chosen separately, its covariant completion again belongs to the scalar current in addition to the gauge-restoring row in the table. Equal heat coefficients are a result of including the original \(F\) profile and both charge orientations, not an input from supersymmetry. The cubic auxiliary-current, non-Abelian antibracket, and marked composite rows have not been computed here. These coefficients restore the two projected gauge Ward identities, not the full one-loop supercharge.

[Replay](replay-superpotential-mixed-currents.js) checks the independent angular and signed profile reductions, the finite heat radial coefficient, and the hatted charge factors.
