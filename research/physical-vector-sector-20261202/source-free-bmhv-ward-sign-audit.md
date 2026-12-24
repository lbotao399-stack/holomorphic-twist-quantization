# BMHV restoring sign: independent Ward and amputation check

Use the [source-free Fierz calculation](source-free-bmhv-fierz-vector-rows.md), with its \(e^{-S_d/\hbar}\) convention and **positive** 1PI insertion of \(\Delta_\xi=\tfrac12\{S_d,S_d\}|_{\xi^1}\). Set
\[
 c_{\rm F}=\frac{g^2 C_A}{24\pi^2},\qquad
 S_V=\frac14\int F_{\mu\nu}^aF_{\mu\nu}^a,\qquad
 B=\bar\gamma_\mu,\quad P=\not p.
\]
Here \(c_{\rm F}\) is a real loop coefficient, not the gauge ghost. The manuscript's negative coefficient in the unamputated \(V_\mu(p)\Lambda(-p)\) symmetry Ward identity is consistent with the computed positive \(c_{\rm F}\{S,S_V\}\) for the 1PI defect. The sign problem is the identification of these two quantities without the graded sign, and can also be checked directly on the propagator shifted by \(S_V\).

## 1. Distinguish a positive 1PI insertion, an ordered correlator and a Ward variation

For a sign-safe marker, let \(\rho\) be an auxiliary odd source written on the **left** of the odd defect \(\Delta_\xi\), and add \(+\rho \Delta_\xi\) to the Euclidean action. Defining \(W_\rho=\hbar\log Z_\rho\) and taking the ordinary Legendre transform \(\Gamma_\rho=J\cdot\varphi-W_\rho\), vary with respect to \(\rho\) at fixed \(\varphi\). The two source-variation terms \((\delta J)\cdot\varphi\) cancel at the stationary value of \(J\); write the fermionic pairings in the same order in both terms. The remaining variation is \(+\rho\langle \Delta_\xi\rangle_J+O(\rho^2)\). Thus the differentiated effective action has the **positive** defect insertion, not its negative. At first loop its primitive coefficient is the Majorana Wick calculation in the other note. Likewise for a classical action counterterm \(+\hbar A\), the master polynomial changes by \(+\hbar\{S,A\}\). Both insertions have the same sign convention.

In contrast, the normalized BV integration-by-parts identity at separated points, as in the [graded Schwinger–Dyson table](../../article_current/sec2_primer.tex), reads
\[
 \big\langle(s-\hbar\Delta_{\rm BV})\mathcal O\big\rangle
 =\frac{(-1)^{|\mathcal O|}}{\hbar}
    \big\langle \mathcal O(\tfrac12\{S,S\}-\hbar\Delta_{\rm BV}S)\big\rangle .
\]
One verifies the parity by expanding \(-\hbar\Delta_{\rm BV}(\mathcal O e^{-S/\hbar})\): the contribution from the BV Laplacian of the Boltzmann weight has \((-1)^{|\mathcal O|}\) by the graded Leibniz rule, and the cross term is \(s\mathcal O\) in the flipped bracket used here. For the ordered pair \(\mathcal O=V_\mu(p)\Lambda(-p)\) the parity is **odd**, hence its Ward variation is **minus** the right-ordered defect correlator. Equivalently it is plus the left-ordered correlator, since both \(\mathcal O\) and the defect are odd. For the scalar composite \(O=\Lambda^TC\Lambda/2\) parity is even, and the separate source-pair derivation is unchanged. In particular one must not substitute the sign of \(-\Delta_\xi O/\hbar\) into this source-free local 1PI insertion.

## 2. Explicit right-amputation calculation for the defect

At ordered fields \(V_\nu(-p),\Lambda(p)\) the positive 1PI insertion from the calculated bubble is
\[
 -i\hbar c_{\rm F}\bar\xi (p^2\bar\gamma_\nu-p_\nu P)\Lambda(p)V_\nu(-p).
\]
Indeed it is \(\hbar c_{\rm F}\{S,S_V\}\) with \(s_\xi V=-i\bar\xi\gamma\Lambda\) and the physical curvature \(dV-g[V,V]\). Use the external vector propagator \(\hbar\delta_{\mu\nu}/p^2\) and the ordered fermion covariance \(\langle\Lambda(-p)\Lambda(p)\rangle=+i\hbar P C^{-1}/p^2\). Pair the external fermion with the rightmost defect gaugino. With the commuting rigid ghost, \(C^{-1}\big(\bar\xi\gamma_\nu\big)^T=\gamma_\nu\xi\). The phases \(-i\) and \(+i\) give a plus. Moreover
\[
 P(p^2B-p_\mu P)=p^2(p_\mu-BP).
\]
Thus the right-ordered correlator divided by \(\hbar\) and then by the common tree contraction \(\hbar\) gives
\[
 \frac{\hbar c_{\rm F}}{p^2}(p_\mu-BP)\xi .
\]
The graded Ward variation has the opposite sign, and so gives exactly the **negative** coefficient printed for \(K_1=K_2\) in the manuscript. The manuscript sentence assigning this coefficient to \(+\langle V_\mu(p)\Lambda(-p)\Delta_0\rangle/\hbar\), with the defect written at the right, omits the odd parity. In the formula for the **positive local** 1PI defect this missing sign cannot be absorbed by moving an external fermion, since no external covariance is present in that local functional.

## 3. Independently determine the restoring sign by varying the transverse propagator

This test does not use the loop trace or any composite source. Add \(+\hbar a S_V\) to the action with \(D,B'\) retained. Hold the tree gauge fermion and unnormalized field and ghost coordinates fixed. Project only the exterior vector against \(p\); in this projection the extra tree two-vector Hessian is \(+\hbar a p^2\mathsf P_T\), with \(\mathsf P_T=\delta-p\otimes p/p^2\). Expanding the inverse propagator gives a factor \(1-\hbar a\) in the transverse vector covariance. The gaugino covariance is unchanged. There is no extra tree antifield vertex from \(S_V\), and the mixed \(VD\) end is longitudinal and drops out of this projection.

With \(S^{\rho\sigma}=-i[\gamma^\rho,\gamma^\sigma]/4\), the \(s_\xi\Lambda\) part of the tree variation is \(-S^{\rho\sigma}\xi F_{\rho\sigma}\). On the internal vector of momentum \(-p\) it gives \(+\frac12[P,B]\xi=(p_\mu-BP)\xi\). The affected term \(\langle V_\mu(p)\,s_\xi\Lambda(-p)\rangle\) therefore shifts by
\[
 -\frac{\hbar^2 a}{p^2}(p_\mu-BP)\xi .
\]
The other term \(\langle(s_\xi V)(p)\Lambda(-p)\rangle\) does not shift in this fixed-coordinate test. Dividing by the common tree contraction \(\hbar\), the relative coefficient is \(-\hbar a\), the **same** sign as the Ward coefficient of the computed positive defect when \(a=c_{\rm F}\). Cancellation requires \(a=-c_{\rm F}\), not \(+c_{\rm F}\), for this representative. Equivalently, the \(V^n\Lambda\) sector tested in the [bubble, triangle and box](source-free-bmhv-fierz-vector-rows.md) is canceled by \(-\hbar c_{\rm F} S_V\) in the positive-insertion convention.

These checks separate the generally adjustable finite representative from the sign in this declared representative. The gauge-kinetic sign conclusion assumes the gaugino kinetic and antifield terms are held fixed in the selected comparison; a simultaneous finite canonical or coupling redefinition must be tracked separately. No claim is made here about \(\xi\Lambda^3\), two-rigid-ghost terms, composite-source normalization, or the existence of a fully restored general-matter \(Q_1\). The manuscript is unchanged on the default branch.
