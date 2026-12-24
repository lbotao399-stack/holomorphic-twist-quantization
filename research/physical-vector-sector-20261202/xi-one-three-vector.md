# The unprojected \(E_O\)-three-vector triangle in pure SYM

Input [holomorphic-twist-quantization e1c7e80](https://github.com/lbotao399-stack/holomorphic-twist-quantization/tree/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14). Same scalar source \(O=\frac12\sum_a\Lambda^{aT}C_d\Lambda^a\), current positive Euclidean Clifford and weight \(\exp(-S_d/\hbar)\) as the direct cubic-source bubble. The graph below consists of the *quadratic* operator SUSY defect \(E_O=\{S_d,O_d\}_d-(s_4 O)_d\), one ordinary three-vector vertex and one ordinary gaugino–gluon vertex. It is a bridgeless \(\xi^1 g^2\) graph in the off-shell \(V_\mu^b(p)\Lambda^d(q)\) row, not the two-gaugino-vertex triangle, the \(-[\Delta_\xi\otimes O]/\hbar\) term, source counterterms, or the sum defining \(s_1\).

## 1. Current action, orientations and reduced numerator

The conventions are the [positive Clifford definition](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/article_current/appendix_conventions.tex#L26-L27), [current BMHV action and SUSY field variation](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/article_current/sec2_primer.tex#L541-L553), and [adjoint covariant derivative](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/article_current/sec3_dr_oneloop.tex#L154-L168). Let \(f_{abc}\) be the current lowered structure tensor and \((T^b)^{ac}=-f_{abc}\) in an orthonormal compact basis. The ordinary pure-gauge cubic action is \(-g f_{abc}(\partial_M V_N^a)V_M^bV_N^c\) from \(F^2/4\). Summing all six placements of the three fixed external leg labels, its Fourier coefficient is
\[
 +ig f_{acb}[\delta_{AB}(k_A-k_B)_\mu+
 \delta_{B\mu}(k_B-p)_A+\delta_{\mu A}(p-k_A)_B],
\]
where the momentum \(k_A\) is on gauge leg \(A\) of color \(a\), \(k_B\) on gauge leg \(B\) of color \(c\), and \(p\) on the external vector of color \(b\) and unrestricted physical index \(\mu\); all momenta enter the ordinary vertex. The action expansion uses its negative. There is no extra symmetry factor for the distinct vertex types.

Put \(r=p+q\). With the source at \(x\), the three-vector vertex at \(y\), and the gaugino vertex at \(z\), use propagator Fourier factors \(e^{ik(x-y)}\), \(e^{i(k-p)(y-z)}\), \(e^{i(r-k)(x-z)}\). The external vector and gaugino are at \(y,z\), respectively, so their Fourier momenta \(p,q\) and the source momentum \(-r\) have the prescribed conservation. Thus \(k_A=-k,k_B=k-p\). Write \(B_\mu=\bar\gamma_\mu\), \(K=\overline{\slashed k}\), \(H=\hat{\slashed k}\), \(P=\slashed p\), \(R=\slashed r\), \(h_m=\hat k_m\), and \(n=d-4=-2\epsilon\). The exact source coefficient linear in its internal gauge field, including its derivative acting on the \(x\) end of the propagator, is
\[
 E_\alpha(k)=H B_\alpha \quad(\alpha\text{ barred}),\qquad
 E_m(k)=(K+H)\hat\gamma_m-h_m\quad(m\text{ hat}).
\]
Indeed \(\bar\xi S^{MN}\Lambda F_{MN}\) gives \(2 \bar\xi S^{MN}\Lambda \partial_M V_N\), with all-bar pairs subtracted. On the \(x\) end the derivative contributes \(+ik_M\); \(2S^{MN}=-i[\gamma^M,\gamma^N]/2\). The \(-h_m\) above is essential for all-hat antisymmetry; the mixed sign on a barred gauge leg follows by anticommuting \(H\) past \(B_\alpha\).

At the ordinary fermion vertex the skew quadratic kernel \((C_d\gamma^B)\otimes T^c\) split into an internal field and the external gaugino gives the full \(-g\) cross term. The contraction is in the order \(\Lambda_{\rm int}(x)\Lambda_{\rm int}^T(z)\), then the external gaugino; its covariance is \(-i(\slashed r-\slashed k)C_d^{-1}/(r-k)^2\). No Wick move of the external odd variable is needed. The phases of the gauge and gaugino vertices and the ordinary fermion line multiply \((-ig)(-g)(-i)=+g^2\); \(C_d^{-1}C_d=I\). The color factor is \(f_{acb}(T^c)^{ad}=(T^b)^{ac}(T^c)^{ad}\) summed over internal colors, namely \({\cal C}_{bd}=\tr_{\rm ad}(T^bT^d)\).

Consequently, with \(L=R-K\), the reduced spin matrix under \(\bar\xi\) and \(\Lambda^d\) is
\[
 \sum_{A,B}E_A(k)(L-H)\gamma^B W_{AB\mu},\qquad
 W_{AB\mu}=\delta_{AB}(p-2k)_\mu+\delta_{B\mu}(k-2p)_A+
               \delta_{\mu A}(p+k)_B,
\]
over \(k^2(k-p)^2(k-r)^2\). The common external hat frame is the physical one; no projection on the ordinary vector or its polarization is made.

## 2. Exact even-hat reduction and tangent

Terms odd under \(\hat k\mapsto-\hat k\) integrate to zero. The first delta uses \(\sum_{\alpha} B_\alpha L B_\alpha=-2L\), \(\sum_{\alpha}B_\alpha H B_\alpha=-4H\), \(\sum_m\hat\gamma_m L\hat\gamma_m=-nL\) and \(\sum_m\hat\gamma_m H\hat\gamma_m=(2-n)H\). Its even part is \((p-2\bar k)_\mu[-n KL+(n+3)h^2]\). For the second delta \(\sum_A E_A(k)(k-2p)_A=-2HP\), giving \(-2h^2 P B_\mu\) after discarding odd terms. The last delta gives \(h^2 B_\mu(R+P)\). Thus the exact integrated numerator reduces before the Gaussian shift to
\[
 -n(p-2\bar k)_\mu K(R-K)
 +h^2[(n+3)(p-2\bar k)_\mu I-2P B_\mu+B_\mu(R+P)] .
\]

On \(\Delta_2\) set \(a=x_1p+x_2r\), \(v=p-2a\), \(\Delta=x_1p^2+x_2r^2-a^2\), \(A=\slashed a\), \(B=\slashed r-\slashed a\). Shift \(\bar k=\bar\ell+a\). The only needed Gaussian means are \(\langle\bar\ell^2\rangle=2/T\), \(\langle\bar\ell_\mu\bar{\slashed\ell}\rangle=B_\mu/(2T)\), and \(\langle h^2\rangle=n/(2T)\). The exact mean is
\[
 \frac nT\left[\mathcal T_\mu(x)+\frac n2v_\mu I\right]-n v_\mu A B,\qquad
 \mathcal T_\mu(x)=\big(\tfrac32p_\mu-9a_\mu\big)I+\tfrac32 B_\mu(R+P).
\]
In particular the leading local logarithmic numerator is not obtained by dropping the \(-n KL\) term before integration.

The unexpanded DR integral is
\[
 \frac{(4\pi\mu_{\rm DR}^2)^\epsilon}{(4\pi)^2}
 \int_{\Delta_2}\!\!d^2x\,\left[
 n\Gamma(\epsilon)\Delta^{-\epsilon}\big(\mathcal T_\mu+\tfrac n2v_\mu I\big)
 - n\Gamma(1+\epsilon)\Delta^{-1-\epsilon} v_\mu A B
 \right].
\]
Generic physical \(p^2,q^2,r^2>0\) make the \(\Delta^{-1}\) corner integrable, so the second term and the \(n^2\) term vanish. Since \(\int_{\Delta_2}1=1/2\) and \(6\int_{\Delta_2}a=p+r\), multiplying by \(n\Gamma(\epsilon)\to-2\) gives the finite amputated local coefficient (one-loop \(\hbar\) stripped):
\[
 \boxed{\frac{g^2{\cal C}_{bd}}{(4\pi)^2}\,
  \bar\xi\left[\left(\tfrac92p_\mu+3q_\mu\right)I-
                  \tfrac32\bar\gamma_\mu(2\slashed p+\slashed q)\right]\Lambda^d.}
\]
The overall sign is for \(+E_O\) in the current [one-loop source identity](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/article_current/sec3_dr_oneloop.tex#L226-L235). No isolated graph is asserted gauge invariant, and its value is not a claim about the summed \(s_1\) or a physical cohomology class.

Run `node replay-three-vector.js`. Independently reproduced with exchanged gauge/fermion loop routing.
