# Unprojected ordered four-vector gaugino box in physical N=1 SYM

Base: lbotao399-stack/holomorphic-twist-quantization at e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14. The current Chapters 3–4 explicitly contain several projected/operator-insertion box families; this note does not call those computations missing. It computes a different check: the full ordinary four-vector off-shell adjoint gaugino box that is part of the bulk one-loop matching. It is neither the full four-vector matching nor the source-dependent s_1.

## Definition and color

Use Euclidean physical momenta and four physical external vector indices \((\mu,\nu,\rho,\sigma)\), with generic nonexceptional external momenta summing to zero. Continue the adjoint Majorana propagator by BMHV, \(d=4-2e\), using \(D_0=i\not\ell\); take \(D=D_0+g\,\bar\gamma_\mu T^a V^a_\mu\) where \(T^a\) are the anti-Hermitian matrices of the real adjoint representation. Rescaling generators or vertex phases to other conventions does not change the reduced tensor below. Four propagator factors \(-i\) give \(+1\). The fermion contribution to the Euclidean action is \(-\tfrac12\operatorname{Tr}\log D\); its quartic coefficient is \(+g^4\operatorname{Tr}(D_0^{-1}\bar\gamma TV)^4/8\). For four independently labeled external sources the coefficient is \(g^4/2\) times the sum over six cyclic orderings of the ordered color trace times the ordered reduced integral (do not multiply by another factor of two for orientation). No polarization or field equations are imposed. In the manuscript's opposite-sign weight convention \(e^{I/\hbar}\), with \(\gamma_{\rm man}=i\gamma\) and \(D_{\rm note}=-iD_{\rm man}\), the kinetic ratio is the same but the quartic entry in \(I_{\rm eff}\) is the negative of the Euclidean-action entry here.

Fix one ordering, \(B_i=\bar\gamma_{\mu_i}\), routing \(\ell+q_i\) on the propagator after \(B_i\). The denominator is \(\prod_i(\ell+q_i)^2\). On the simplex \(\sum_i x_i=1,\ x_i\ge0\), write \(\bar q=\sum x_i q_i\), \(a_i=q_i-\bar q\), and \(\Delta=\sum x_iq_i^2-\bar q^2\). Loop shifts use only physical momenta. Nonexceptional Euclidean momenta make the massless parameter integrals IR convergent; a common positive denominator mass \(M\) can also be inserted as an IR check by replacing \(\Delta\) with \(\Delta+M^2\), leaving the numerator unchanged.

## Barred-sector integral in both prescriptions

For \(\mathcal T_j(x)\), take the ordered trace \(\operatorname{tr}\prod_i B_i(\not a_i+X)\). Replace any exactly \(2j\) \(X\)'s by the sum over Wick pairings using \(\langle X_\alpha X_\beta\rangle=\delta_{\alpha\beta}/2\); the replacement means insert physical gamma matrices at the corresponding slots. This is a finite explicit index formula (respectively 1, 6, and 3 Wick patterns for \(j=0,1,2\)). The Gaussian with Schwinger total time \(T\) gives \(\sum_j T^{-j}\mathcal T_j(x)\). The barred BMHV result, with dimensional scale \(\mu\), is
\[
 I^{\rm bar}_{\rm DR}={ (4\pi\mu^2)^e\over (4\pi)^2}
 \int_{\Delta_3}d^3x\sum_{j=0}^{2}
 \mathcal T_j(x)\Gamma(2+e-j)\Delta^{j-2-e}.
\]
In Costello's free heat-kernel gauge, the gaugino-to-gaugino edge at rigid ghosts zero has the ordinary physical Dirac propagation with Schwinger time \(t\in[\varepsilon,L]\). For the comparison use \(L=\infty\) at nonexceptional momenta. In the raw four-dimensional box the same integral is
\[
 I^{\rm bar}_{\rm HK}(\varepsilon)={1\over (4\pi)^2}
 \int_{\Delta_3}d^3x\sum_{j=0}^{2}\mathcal T_j(x)
 \int_{\varepsilon/\min_i x_i}^\infty dT\,T^{1-j}e^{-T\Delta}.
\]
The domain is exact: \(t_i=x_iT\ge\varepsilon\). This is the ordinary one-loop graph, not a cut graph. The terms \(j<2\) have equal limits. Write \(A=\delta_{\mu\nu}\delta_{\rho\sigma}\), \(B=\delta_{\mu\rho}\delta_{\nu\sigma}\), \(C=\delta_{\mu\sigma}\delta_{\nu\rho}\). The three Wick traces for \(j=2\) yield summed \(\mathcal T_2=8(A+C)-16B\), independent of \(x\). Thus the log residue after simplex integration is \(R=\mathcal T_2/6\). In \(\overline{\rm MS}\), the finite \(j=2\) integrand is \(-\mathcal T_2\log(\Delta/\mu^2)\). In the heat scheme subtract \(R\log(1/(\varepsilon\mu^2))/(4\pi)^2\). The finite \(j=2\) integrand is then \(\mathcal T_2[-\log(\Delta/\mu^2)+\log\min x_i-\gamma_E]\). A uniform point of the simplex has \(P(\min x_i>u)=(1-4u)^3\), hence \(E[\log\min x_i]=-\log4-H_3\), \(H_3=11/6\). Integrability at the simplex boundary follows from the integrable \(\log\min x_i\) and \(\log\Delta\). Therefore the barred finite difference (heat minus DR) is \(-(\log4+\gamma_E+11/6)R/(4\pi)^2\). This finite constant uses the specified heat subtraction; it is not itself scheme invariant.

## Evanescent finite piece specific to BMHV

Odd hat terms vanish. Only the highest loop-degree terms in the remaining even-hat sectors survive as \(e\to0\): shifting numerators by physical external momenta lowers their UV degree, so these terms have the evanescent factor but no compensating pole. The relevant mixed and pure hat radial integrals, including simplex volume, are
\[
 \int {d^d\ell\over(2\pi)^d}{(\hat\ell^2)^2\over\prod_i(\ell+q_i)^2}
 \longrightarrow {-1\over 6(4\pi)^2},\qquad
 \int {d^d\ell\over(2\pi)^d}{\hat\ell^2\bar\ell^2\over\prod_i(\ell+q_i)^2}
 \longrightarrow {-1\over 3(4\pi)^2},
\]
where \(\bar\ell^2\) can equally be taken after the Feynman shift. They follow from Gaussian factors \((-e)(1-e)/T^2\) and \((-e)2/T^2\) multiplying \(\Gamma(e)\) in the time integral and simplex volume \(1/6\). Put two hat slashes at any two propagator slots: moving both through the remaining physical factors gives an odd total number of crossings (sign minus), and the two remaining physical slash components average to \(\delta_{\alpha\beta}\bar\ell^2/4\). Summing four cyclic adjacent placements for the two barred slashes gives \(-8\,\operatorname{tr}(B_1B_2B_3B_4)\) for the resulting traces, before the universal factor \(+1/[12(4\pi)^2]\). The two opposite placements give \(16(A+C)\). Four hats give \(+\operatorname{tr}(B_1B_2B_3B_4)\) with radial factor \(-1/[6(4\pi)^2]\). Using the four-dimensional trace \(4(A-B+C)\), the complete surviving hat part is
\[
 I_{\rm DR}^{\rm hat}={-2(A+C)+\frac{10}{3}B\over (4\pi)^2}.
\]
Consequently the full ordered finite matching tensor, heat minus dimensional, is
\[
 {-(\log4+\gamma_E+11/6)R+2(A+C)-\frac{10}{3}B\over (4\pi)^2}.
\]
In particular, on four equal physical polarizations one has \(R=0\) but \(I^{\rm hat}_{\rm DR}=-2/[3(4\pi)^2]\), so dropping the hat terms before integration fails even in a channel with zero barred log residue. This is a raw graph component, not a claim about a gauge-invariant amplitude or uniquely required counterterm. Its local polynomial must be kept when the full vector, ghost, scalar, auxiliary, antifield and cut sectors are assembled. The exact Clifford replay checked all 256 physical index choices. Next check: sew this bulk counterterm channel to the unprojected vector source Ward sector, with source-renormalization terms retained separately.

## A marked physical vector-sector composite insertion

This is the ordinary one-source renormalization graph in the \(s_1\) workflow, not the SUSY cut or the full \(s_1\) row. Let the local spinor kinetic insertion be defined by a scalar source \(J\) through
\[
 D_J=D+\tfrac12\{J,\bar D\},\qquad
 D=\bar D+\hat D,\quad \bar D=\bar\gamma\!\cdot(\bar\partial+gTV),\quad
 \hat D=\hat\gamma\!\cdot\hat\partial .
\]
Thus \(\delta S/\delta J\) includes the covariant derivative's explicit vector leg and the derivative insertion on fermion lines. The source is physical, so \([J,\hat D]=0\). Here compute the zero-momentum source coefficient, while keeping all four external vector momenta nonexceptional. This suffices to give the momentum-independent local term in this superficially logarithmic channel; no claim about the full source-momentum kernel at finite \(L\).

In DR expand the determinant at constant \(J\). The local prefactor \(D_J=(1+J)(\bar D+(1+J)^{-1}\hat D)\) contributes no four-vector term. For \(D_z=\bar D+z\hat D\), rescale the continued \((-2e)\)-dimensional loop momentum \(k_{\rm hat}\mapsto z k_{\rm hat}\). The full ordered four-vector integrand is then unchanged except the measure \(z^{2e}\); external vertices and momentum are physical. Thus the exact marked raw DR integral at this momentum is \(-2e\) times the unmarked integral. Its finite limit is \(-2R/(4\pi)^2\), including the sum of the four marked vector vertices and the four ordinary derivative insertions on the internal edges. No \(1/e\) pole survives in the sum.

In the heat kernel calculation let \(h_i=e^{-\varepsilon(\ell+q_i)^2}\) at \(L=\infty\). The ordinary product of the four regulated propagators supplies \(\prod_i h_i\). The four replacements \(gW\mapsto JgW\) give \(+4\) times that product. The derivative insertion at propagator \(i\) gives \(-S_{\varepsilon,i}D_{0,i}S_{\varepsilon,i}=-h_i S_{\varepsilon,i}\), so the four additional graphs give minus the sum of \(h_i\). Hence the exact marked heat-kernel integral uses multiplier \(\prod_i h_i(4-\sum_i h_i)\) in the bare four-dimensional loop integral. Its surviving contribution is local: at fixed momenta the multiplier tends to zero and a subtracted integrand with one extra UV power of decay tends to zero by domination. The leading homogeneous large-momentum tensor is the usual \(R\), with radial factor \(4(e^{-4\varepsilon\ell^2}-e^{-5\varepsilon\ell^2})\); the exact radial integral is \(4\log(5/4)\). The result is \(4\log(5/4)R/(4\pi)^2\). Sending \(L\) to infinity was used here; an IR-scale-dependent, off-shell Wilsonian kernel is a separate object.

For a nonzero exact color test, take real adjoint SU(2) with \( (T_a v)=e_a\times v \). The ordered trace is \(\delta_{ab}\delta_{cd}+\delta_{ad}\delta_{bc}\). Choose external colors \((1,1,2,2)\) and physical vector indices \((0,0,1,1)\). Four of the six cyclic orderings contribute color one and \(R=4/3\); the two alternating orderings have color zero. The ordered residue sum is \(16/3\), before the common \(g^4/2\). In the physical Euclidean-action sign of this note the two schemes therefore give genuinely different finite entries for the same marked kinetic representative. Their difference is a finite local source matching term, not an anomaly or a determination of \(s_1\). A computation extracting \(s_1\) must carry this source matching also on \(s_0O\), the corresponding evanescent/cut source graphs and the restored bulk Slavnov–Taylor action.

## An unprojected antifield check

Put all vector colors along a single Cartan generator \(T\); this is a specialization of ordinary external sources, not background-field gauge. Summing the six cyclic orders now kills \(R\), but yields \(4(A+B+C)/3\) for the finite heat-minus-DR tensor before \(g^4\operatorname{tr}_{\rm ad}T^4/[2(4\pi)^2]\). The isolated gaugino matching is therefore the local functional \(C_T\int(V_\mu V_\mu)^2\), with
\[
 C_T=\frac{g^4\,\operatorname{tr}_{\rm ad}T^4}{12(4\pi)^2}.
\]
In a BV convention \(\{S,V^{\ddagger\mu}\}=\delta S/\delta V_\mu\), its contribution to the linear vector-antifield row is \(4C_T V_\mu V_\nu V_\nu\). The BV Laplacian on the linear insertion itself vanishes; the source commutator and all the other bulk channels still have to be combined. The Cartan gauge variation from \(s_0V_\mu=-\partial_\mu c+\cdots\) is \(-4C_T\int (V_\nu V_\nu)V_\mu\partial_\mu c\). This is not an \(F^2\) quartic and is useful as a finite contact test of the regulator-restoration calculation. It is not the bulk QME defect summed over fields or a \(\xi\)-linear physical charge. The sign reverses for the manuscript effective interaction as described above.

Run the exact Clifford and color control with `node replay-box.js`. The control covers all 256 choices of physical Lorentz indices and the cyclic color check, not a substitute for the analytic integrations above.
