# Quadratic rigid Ward restoration for external massless Abelian matter

Complete the two quadratic, one-chiral-SUSY-ghost Ward projections for a massless charged multiplet with \(W=0\), in the common physical \(\sigma=1\) gauge. This calculation keeps \(F,\bar F,D,B'\) and uses the sterile-partner BMHV prescription for matter. It does not compute cubic rigid transformations, the opposite-chirality algebra, or the induced operation on composite operators.

Use \(a=ge_i\) for a single physical matter flavor, with \(e_i\) its gauge charge in an anomaly-free collection, \(C_d\) the Majorana charge-conjugation matrix, and \(J=P_L-P_R\) the difference of the chiral projectors. Let \(p\) be physical Euclidean momentum, \(p^2>0\); \(I_{11}(p)\) is the two-original-edge scalar bubble including \(1/(4\pi)^2\) after radial integration. In heat graphs let \(h_\varepsilon(k)=e^{-\varepsilon k^2}\) be the profile on each original edge, at \(L=\infty\) with fixed \(p\). A numerator identity does not remove an original profile. In BMHV use full-dimensional scalar and vector-auxiliary kinetic terms and a full scalar covariant derivative, sterile barred chiral fermion interactions, and \(d=4-2\eta\); no external field or external momentum has hats. The full scalar continuation is gauge covariant; a barred scalar current with a full \(d\)-dimensional kinetic term would introduce a different bare gauge defect.

## 1. The ordinary matter fermion kinetic coefficient

The two bubbles are the vector-current with internal matter fermion, and gauge Yukawas with internal gaugino and scalar. Neither \(D\) nor \(B'\) has a fermion-pair action vertex. There is no purely fermionic seagull. Work with the ordered skew quadratic Hessian, so an overall \(1/2\) in the action is not another factor on the graph.

In the current bubble the mixed block is \(U_\mu=ia C_d\bar\gamma_\mu J V_\mu\) with \(U_\mu^T=-U_\mu\) as in the [gauge-defect calculation](exterior-matter-majorana-gauge-breaking.md). The internal physical sterile-pair block is \(P_{\Psi\Psi}(k)=-i\bar{\not k}C_d^{-1}/k^2\). Suppressing denominators, \(UPU^T\) gives \(-ia^2 C_d\sum_{\mu=1}^4\bar\gamma_\mu J\bar{\not k}\bar\gamma_\mu J\). Two barred factors preserve chirality, so the \(J\)'s cancel; the sum is \(-2\bar{\not k}\). The signed ordinary numerator is therefore \(+2ia^2 C_d\bar{\not k}\). Four directions, not \(d\), occur at the sterile current.

The Yukawa mixed block with exterior \(\Psi\) and interior gaugino is \(C_d\widetilde Y\), with \(Y_L=-i\sqrt2 a\,\bar\phi P_L\), \(Y_R=+i\sqrt2 a\,\phi P_R\) and \(\widetilde Y=C_d^{-1}Y^TC_d=Y\) for this flavor. Its Schur Hessian is \(+iC_d\widetilde Y\not k Y/k^2\) before the scalar contraction. Only \(LR\) and \(RL\) pair; each scalar contraction is \(2a^2\) with its opposite exterior chiralities. Thus the two terms retain only \(\bar{\not k}\) even though the gaugino covariance is full-dimensional, and they add to \(+2ia^2 C_d\bar{\not k}\). Both families have scalar denominator \(k^2(p-k)^2\) and the same two profiles in heat. Reflection \(k\mapsto p-k\) replaces \(\bar k\) by \(p/2\) exactly in each. Relative to \(iC_d\not p\), the signed kinetic correction is
\[
 Z_\psi^{\rm ord}=2\hbar a^2 I_{11}(p).
\]

## 2. The auxiliary-antifield bubbles and their relative sign

Here \(\delta\) denotes the correction to the tree \(s_\xi\bar F\) from the ordinary bulk vertex with exterior \(\bar F^\ddagger\) and the appropriate exterior projection of \(\Psi\). There is a direct replacement at the marked endpoint of **each** bubble of section 1. This is a bare vertex identity, not a quantum Ward assumption. In the [off-shell action](../../article_current/sec3_action_gauges.tex), let \(M_\xi\) be the constant map on the chiral ghost defined by \(s_\xi\Psi=M_\xi F\), with vanishing gauge ghost. Collect all terms linear in \(F\) in the *classical* variation of the physical action. Only \(-\bar F F\) and the variation of the Majorana action through \(\Psi\) can contribute, since \(W=0\), \(s_\xi F=0\), and no other transformation contains \(F\). In the ordering with \(F\) on the right this coefficient is the directional derivative of the physical action along \(M_\xi\) minus \(s_\xi\bar F\). Thus the \(\bar F^\ddagger\) vertex is obtained by replacing the \(M_\xi\)-selected spinor in one endpoint of the Majorana kinetic, vector-current, or gauge-Yukawa action by \(M_\xi\bar F^\ddagger\), with the antifield on the right. For the skew bilinear the two ways of replacing a spinor give equal ordered terms (the minus from exchanging the odd entries cancels skew transposition), canceling the tree Majorana half. There is one ordinary marked endpoint, not a doubled bubble. This prescription gives respectively the bare derivative term, its \(\xi V\bar\Psi\) connection, and the bare \(\xi\Lambda\bar\phi\) term of the printed auxiliary transformation. It fixes the relative sign of the two replacements without treating the commuting rigid ghost as a dynamical fermion. In BMHV the equality is used for the physical interaction vertices and barred tree derivative only; it is not an assertion about the sterile free hatted equation.

Replace the single marked endpoint in \(UPU^T\) or \(C_d\widetilde Y\not k Y\) before integration. These are the only two one-loop 1PI \(\delta\) graphs. The first has the dressed \(\xi V\bar\Psi\) vertex, the ordinary vector current, and the free vector and matter Majorana lines. The second has the \(\xi\Lambda\bar\phi\) vertex, the conjugate gauge Yukawa, and the free scalar and gaugino lines. Each endpoint sees the same other line and same momentum as in section 1, so its numerator after the replacement equals the corresponding kinetic numerator mapped by \(M_\xi\) to the tree \(s_\xi\bar F\) tensor. In particular there is a **positive** unit \(\hbar a^2 I_{11}\) from each family relative to that tensor. A mixed \(VD\) line would need a \(\Psi\Psi D\) partner, which is absent; the exterior auxiliary gauge antifield vertex cannot source an interacting Abelian ghost, and a marked tree derivative followed by a self-energy is not 1PI. The result is
\[
 \delta_{\rm ord}=2\hbar a^2 I_{11}(p)=Z_\psi^{\rm ord}
\]
also at finite \(\varepsilon,L\) for ordinary graphs. Thus the physical local projection \(Z_\psi+\gamma=Z_F+\delta\) already holds in these coordinates (\(\gamma_{\rm ord}=Z_F=0\)), in both regulators with the same subtraction for the paired pole. This is not a statement about all finite-scale BV cuts.

## 3. Exterior scalar kinetic diagrams

For fixed exterior \(\bar\phi(p),\phi(-p)\), route the internal scalar by \(k\) and the vector/auxiliary by \(k+p\). Square brackets below denote the integrand with common two-edge \(k^2(k+p)^2\) denominator, with actual original profiles when used. A true one-vertex tadpole is listed separately. Strip \(\hbar a^2\). In the vector exchange the two scalar currents have the same \((k-p)_\mu\); their distinct-vertex Gaussian action sign is minus. The mixed \(VD\) pair has opposite signs since the momentum entering the auxiliary swaps sign between the two placements, while the current factor \((k-p)\) is unchanged. Finally \(DD=-h\) in the physical gauge, giving plus after the crossed-bubble action sign. The matter auxiliaries have no vertices for \(W=0\). The scalar seagull has a single vector contraction with \(+d\) (heat \(+4\)); there is no additional \(1/2\) on the complex scalar quadratic.

For the two gauge Yukawas, integrate the matter fermion first in the doubled Majorana Gaussian. The gaugino Hessian changes by \(U P_\Psi U^T\) with \(U=C_dY\); differentiation of \(-\frac12\operatorname{Tr}\log A_\Lambda\) then gives \(-\frac12\operatorname{Tr}P_\Lambda U P_\Psi U^T\). The \(P_\Lambda=-i\not\ell C_d^{-1}/\ell^2\) phase cancels the \(+i\) from \(U P_\Psi U^T\), so the remaining trace is negative. There are two chirality orderings with coupling product \(2a^2\) and trace \(2\bar k\cdot\bar\ell\) for each; the ordinary Majorana half remains on this closed trace. With \(\ell=k+p\) this gives \(-4\bar k\cdot(\bar k+p)\) in BMHV and the same formula without bars in heat. The hats of the gaugino cannot enter this trace through the physical barred matter covariance.

The signed list is consequently
\[
\begin{array}{c|c}
 \text{family}&\text{coefficient or numerator}\\ \hline
 VV\ \text{exchange}&-(k-p)^2\\
 VD\ \text{exchange, two placements}&0\\
 DD\ \text{contact and scalar}&+(k+p)^2\\
 \text{gauge Yukawas}&-4 k\cdot(k+p)+4\hat k^2\ \text{(hat term only in BMHV)}\\
 VV\ \text{seagull}&+d \text{ on the true one-edge tadpole}.
\end{array}
\]
At each fixed regularization, the terms proportional to \(p^2 I_{11}\) cancel: use \((k-p)^2=2k^2+2p^2-(k+p)^2\), \(2k\cdot(k+p)=k^2+(k+p)^2-p^2\), and equality of the two canceled-denominator integrals by reflection. Define \(J_\varepsilon(p)=\int d^4 k\,h_\varepsilon(k)h_\varepsilon(k+p)/[(2\pi)^4 k^2]\), \(T_\varepsilon=\int d^4 k\,h_\varepsilon(k)/[(2\pi)^4 k^2]\). After reduction the heat scalar coefficient is \(-4J_\varepsilon(p)+4T_\varepsilon\); the DR reduced single-denominator integrals are scaleless, leaving only \(4\int \hat k^2/[k^2(k+p)^2]\).

In heat an elementary Schwinger integral gives
\[
 (4\pi)^2J_\varepsilon(p)=
 \int_\varepsilon^\infty \frac{dt}{(t+\varepsilon)^2}
       \exp[-t\varepsilon p^2/(t+\varepsilon)]
 =\frac1{2\varepsilon}-\frac38p^2+O(\varepsilon p^4).
\]
The exponent parameter is bounded by \(\varepsilon p^2\), which bounds the integrated quadratic Taylor remainder. The slope is \(-\varepsilon\int_\varepsilon^\infty t(t+\varepsilon)^{-3}dt=-3/8\), and \((4\pi)^2T_\varepsilon=1/\varepsilon\). Subtract the power term \(+2/\varepsilon\), keeping the renormalized scalar mass zero. In DR, a barred Feynman shift and the angular weight \((d-4)/d\) give
\[
 \int\frac{\hat k^2}{k^2(k+p)^2}
 =\frac{d-4}{2}\int_0^1 dx\int\frac{d^dk}{(2\pi)^d}
        \frac1{k^2+x(1-x)p^2}
 \ \longrightarrow\ \frac{p^2}{6(4\pi)^2}.
\]
Here \(d/2\) in the numerator reduction follows by integration by parts, and the massive tadpole has pole \(-x(1-x)p^2/[(4\pi)^2\eta]\). Thus in the stated subtractions the finite relative scalar kinetic corrections are
\[
 Z_\phi^{\rm DR}=+\frac{\hbar a^2}{(4\pi)^2}\frac23,
 \qquad
 Z_\phi^{\rm HK}=+\frac{\hbar a^2}{(4\pi)^2}\frac32.
\]

## 4. Restoring the two local projections

The [independent ordinary calculation](rigid-matter-antifield-bubble.md) gave \(\beta_{\rm ord}=-2\hbar a^2I_{11}(p)\); the other ordinary transformation coefficient is \(\alpha=0\). Therefore \(Z_\psi+\beta_{\rm ord}=0\) including its finite subtraction when the same scalar integral prescription is used. The residual in \(Z_\phi+\alpha-Z_\psi-\beta_{\rm ord}\) after the declared mass subtraction is exactly \(Z_\phi\), the numbers above. Holding the kinetic coefficients and \(\alpha,\gamma,\delta\) fixed, **add** \(+2/3\) in DR or \(+3/2\) in heat to the relative \(\beta\) vertex, in units \(\hbar a^2/(4\pi)^2\). The second local projection is already satisfied. This specifies restoring representatives for the two quadratic one-\(\xi\) constraints, not a unique choice of canonical representative, a proof of the nonlinear master equation, or the full \(Q_1\).

[Replay](replay-rigid-auxiliary-matter.js) checks the Majorana spin-chain multipliers, signed scalar polynomial identities, Schwinger contact slope, and simplex moment.

[The subsequent exterior-vector calculation](rigid-matter-vector-connections.md) checks the covariant completion of the spinor-antifield coefficient and the retained-\(F\) companion of the fermion-current restoration.
