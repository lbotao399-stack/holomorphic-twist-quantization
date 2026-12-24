# Independent nonlinear BMHV bulk Fierz insertion on the scalar source

Work at the one-rigid-ghost \(\xi g^3 V_\mu^b(p)V_\nu^c(s)\Lambda^e(q)\) local coefficient for the physical Majorana source \(O=\Lambda^TC_d\Lambda/2\). Use the manuscript's pure semisimple BMHV action, standard gauge related to Lorenz by its canonical shear, positive Clifford, \(e^{-S_d/\hbar}\), and real adjoint \((T^b)^{af}=-f_{abf}\). All external momenta are physical and nonexceptional; the source has momentum \(-p-s-q\). Set \(B=\bar\gamma_\mu,\ E=\bar\gamma_\nu\), \(d=4-2\eta\), and \(\mathcal C_{bce}=\operatorname{tr}(T^bT^cT^e)\).

## 1. Exhaustion of the bare one-rigid-ghost bulk terms

The [full pure BMHV master defect](../../article_current/sec2_primer.tex) has a single \(\xi^1\) term,
\[
 \Delta_\xi=\frac{ig}{2} f_{ABC}
       (\Lambda^{AT}C_d\gamma^M\Lambda^C)(\bar\xi\gamma_M\Lambda^B).
\]
The remaining antifield terms are quadratic in the rigid ghost. Rigid ghosts are constant coefficients without Wick lines, so these cannot feed the row. A canonical gauge shear cannot add a piece to the one-rigid-ghost defect because it is field-only. The pure gauge BRST defect at \(\xi=0\) vanishes in the chosen vectorlike adjoint continuation. These are statements about the bare tree defect, not about local counterterms.

In a primitive cycle \(O\) has two ordinary gaugino endpoints, the cubic defect has two ordinary gaugino endpoints and its remaining gaugino is exterior. At the targeted valence each ordinary cubic supplies one exterior vector and must have two gaugino endpoints to continue this cycle, so there are two \(V\Lambda\Lambda\) vertices. A cycle cannot substitute \(V^3\) or a ghost vertex midway, since its exterior slot is a vector and it would not accept the next gaugino. A single ordinary quartic has no gaugino endpoints in the pure action. Attaching an ordinary \(V^3\) tree to an exterior vector by a bridge is not a primitive one-loop marked insertion. The propagator on the cycle is exclusively the gaugino propagator at \(\xi=0\), which is the same in both covariant gauges used here.

## 2. Signed spin-color reduction for all three cycles

As in the [one-vector triangle](xi-one-bulk-fierz.md), pull the exterior odd \(\Lambda^e_k\) to the last position in the defect. The internal skew action matrix has entries \(-ig f_{ers} K_{ijk}\), with
\[
 K_{ijk}=(C_d\gamma^M)_{ij}(\bar\xi\gamma_M)_k
       +(C_d\gamma^M)_{jk}(\bar\xi\gamma_M)_i
       +(C_d\gamma^M)_{ik}(\bar\xi\gamma_M)_j .
\]
The other matrices are \(A_O=C_d\), \(A_b=-g C_d B T^b\), \(A_c=-g C_d E T^c\) in the signed Wick expansion. For four distinct quadratic insertions the connected Gaussian coefficient is the negative sum of the three unoriented cyclic traces. Indeed the quartic term in \(\frac12\operatorname{Tr}\log(I-P\sum_j z_jA_j)\) has coefficient \(-1/(2\cdot4)\). Differentiating once in each \(z_j\) gives 24 permutations; four rotations and equality of the two orientations (skew transpose in the integrated indices of both \(P\) and \(A_j\)) leave exactly three signed traces. This also gives a direct Wick prescription with no extra \(1/2\) and no independent additional Bose factor.

Orient the cycle starting at the defect so the exterior \(b\) is encountered before \(c\). Then the three cases put \(O\) before \(b\), between \(b,c\), or after \(c\). All have color \(\mathcal C_{bce}\); reversing \(b,c\) simultaneously reverses the oriented spin expression and adjoint trace, and is already counted by the Gaussian orientation rule. The four propagator phases and three non-source matrices give \((-i)^4(-g)^2(-ig)=-i g^3\), which multiplies the Gaussian minus to give \(+i g^3\) for \(\Delta_\xi O\). The Ward extraction carries a separate **minus**, from \(-\Delta_\xi O/\hbar\).

For an oriented cycle with successive internal momenta \(k_0,\ldots,k_3\), form the ordered Clifford word \(W\) from the four slashes and the two ordinary vertices \(B,E\). If the first edge is \(e^{ik_0(z-v_1)}\), take \(k_{j+1}=k_j-p_{v_{j+1}}\), with \(p_O=-p-s-q\), \(p_b=p\), \(p_c=s\). The loop denominator is \(\prod_j k_j^2\). The first term of \(K\) gives the odd trace \(\operatorname{tr}(W\gamma^M)=0\). Since \(W\) has six gamma factors, \((W C_d^{-1})^T=-\operatorname{rev}(W)C_d^{-1}\). Thus the other two terms give \(\bar\xi\sum_M\gamma_M(W-\operatorname{rev}W)\gamma^M\). Reversal at even Clifford grades \(0,2,4,6\) has signs \(+,-,+,-\). The grade-six part vanishes **also off shell**: for each loop momentum all physical exterior vectors and all four shifted slashes lie in the span of the four physical directions and the single vector \(\hat k_0\) in the hat space. An antisymmetric sixfold exterior product constructed from five directions is zero. Therefore \(W-\operatorname{rev}W\) is purely grade two and the exact BMHV spin numerator is
\[
 (d-4)\bar\xi(W-\operatorname{rev}W).
\]

## 3. UV residue and independent comparison

Let \(A=\not k\), \(u=k^2\) in the zeroth UV Taylor jet. External momenta were kept in the loop denominator and numerator until identifying this UV coefficient. The possible words and their exchanged angular coefficients are

| Position of the source | Zeroth-jet \(W\) | \(\langle W-\operatorname{rev}W\rangle/(u^2[B,E])\) |
|---|---|---:|
| Before \(b\) | \(u B A E A\) | \((2-d)/d\) |
| Between \(b,c\) | \(u A B E A\) | \((d-4)/d\) |
| After \(c\) | \(u A B A E\) | \((2-d)/d\) |

In the outside cases use \(\langle A E A\rangle/u=(2-d)E/d\) and its \(B\) counterpart. In the middle case apply the rank-two Clifford sandwich to \(A[B,E]A\). Its own evanescence is **in addition** to the common \(d-4\) factor; it contributes no finite term. The angular coefficients sum to \(-1\) for symbolic \(d\).

For a check on the unit radial pole use a positive auxiliary infrared mass \(m\) on the isolated UV Taylor term. The radial integral \(\int d^dk\, (k^2)^2/(k^2+m^2)^4/(2\pi)^d\) has coefficient
\(\Gamma(2+d/2)\Gamma(2-d/2)(m^2)^{d/2-2}/[6(4\pi)^{d/2}\Gamma(d/2)]\), with residue \(1/(4\pi)^2\) at \(\eta=0\). The difference from the original nonexceptional integrand after this subtraction is UV integrable (one better power), and its ordinary finite part is killed by \(d-4\). This does not set the massless external momenta to zero inside an unregulated integral. Hence \((d-4)\cdot(-1)/\eta\) gives \(+2\) in the bare connected defect graph. With the Ward insertion sign the result in units \(i\hbar g^3\mathcal C_{bce}\bar\xi[B,E]\Lambda^e/(4\pi)^2\) is
\[
 s_{1,\mathrm{bulk\;evanescent}}^{\mathrm{raw}}=-2 .
\]
The [exact replay](replay-nonlinear-scalar-bulk-fierz.js) independently tests all three angular contractions, the off-shell grade-six exclusion, and the four-insertion Majorana Wick sign.

The independently computed [marked curvature difference](nonlinear-scalar-two-vector-barred-bmhv.md) is \(-3/2\): \(E_O=\{S_d,O\}_d-P_d\) inserts the full-minus-barred curvature once with a **plus** sign; the auxiliary \(D\Lambda\) terms cancel in this source basis difference. Thus the raw BMHV residual is \(-7/2\). The difference from direct UV Costello, \(3\log(3/4)+7/2\), agrees coefficient by coefficient with the [independent ordinary input, action, and outgoing matching](nonlinear-scalar-two-vector-raw-sewing.md). This closes the selected **raw** local two-vector jet across these regulators. It is not a proof that the full renormalized Ward complex has already been normalized, and it does not determine the finite nonlinear restoring action or the full \(Q_1\).
