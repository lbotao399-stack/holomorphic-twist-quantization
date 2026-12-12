# Source-free one-rigid-ghost BMHV Fierz bubble, triangle and box

We compute the three pure-SYM source-free \(V^n\Lambda\) components, \(n=1,2,3\), of the **positive insertion** of the bare bulk defect \(\Delta_\xi=\tfrac12\{S_d,S_d\}|_{\xi^1}\). No marked composite \(O\) is present. This distinction is important: the composite Ward term was \(-\Delta_\xi O/\hbar\), while in the source-free master expression a local restoring functional \(C\) enters as \(+\hbar\{S,C\}\). Define \(S_V=\frac14\int F_{\mu\nu}^aF_{\mu\nu}^a\). Our conventions are \(T^b_{af}=-f_{abf}\), \(\nabla=\partial+g V^bT^b=\partial-g[V,\cdot]\), \(F=dV-g[V,V]\) in components, \(s_\xi V=-i\bar\xi\gamma\Lambda\), positive Euclidean Clifford, \(P_F(k)=-i\not k C_d^{-1}/k^2\), and ordinary Wick Hessian \(-g C_d\gamma_\mu T^b\). Put \(d=4-2\eta\), \(\operatorname{tr}_{\rm spin}1=4\). D and the multiplier remain in the BV theory; the calculation projects onto only the indicated exterior fields. All exterior momenta and Lorentz indices are physical and are kept generic before extraction of UV poles.

## 1. Spin, color and normalization common to the three rows

At one \(\xi\) the only bare pure BMHV master defect is the cubic gaugino term in [the defining action](../../article_current/sec2_primer.tex). It is unchanged in the standard gauge by the canonical shear and its ordinary vector-multiplet gaugino covariance is unchanged. A primitive cycle has two internal gauginos and one exterior gaugino at the cubic defect. Every other vertex in the cycle has one exterior vector, so all its vertices are ordinary \(V\Lambda\Lambda\). No other bosonic or ghost vertex can continue the gaugino cycle; external tree branches are not primitive insertions. The absence of a higher-\(\xi\) contribution follows because rigid ghosts are coefficients, not propagating fields.

Write the skew defect Hessian with exterior \(\Lambda^e_k\) at the right as \(-ig f_{ers} K_{ijk}\), with \(r,s\) its internal colors and
\[
 K_{ijk}=\sum_M\big[(C_d\gamma^M)_{ij}(\bar\xi\gamma_M)_k+
       (C_d\gamma^M)_{jk}(\bar\xi\gamma_M)_i+
       (C_d\gamma^M)_{ik}(\bar\xi\gamma_M)_j\big].
\]
The sign follows by moving the exterior gaugino out of the original \(A,C,B\) order of the defining \(+ig f_{ABC}/2\) insertion; see [the explicit three placements](xi-one-bulk-fierz.md). A cyclic trace in which the covariances hold an ordered Clifford word \(W\) contracts \(X_{ij}K_{jik}\), \(X=W C_d^{-1}\). The first term is \(\bar\xi\sum_M\operatorname{tr}_{\rm spin}(W\gamma^M)\gamma_M\). The second and third give \(\bar\xi\sum_M\gamma_M(X+X^T)C_d\gamma^M\). Here \(W\) always has odd length, so \(X^T=\operatorname{rev}(W) C_d^{-1}\). Clifford reversion retains the odd ranks one and five in \(W+\operatorname{rev}W\). The rank-five piece can only have a single hat direction, because every momentum is a shifted copy of the same loop momentum with a physical shift. Its tensor coefficient is odd under \(\hat k\mapsto-\hat k\), and the physical-momentum denominators are even. Thus it integrates to zero before any pole is used. The **rank-one combination** from all three terms is
\[
 [4+2(2-d)]\bar\xi W_1=-2(d-4)\bar\xi W_1 ,
\]
where \(W_1\) is the rank-one part of \(W\). The trace term \(4W_1\) is essential; it did not appear in the even-word scalar-source calculation.

For \(n\) ordinary vertices the connected Gaussian coefficient of the distinct labeled quadratic insertions is obtained from \(\tfrac12\operatorname{Tr}\log(1-P\sum z_j A_j)\). Rotations of the \(n+1\) slots cancel the factor \(n+1\) in the logarithm. There is one orientation with weight \(-1/2\) for \(n=1\), one unoriented trace with weight \(-1\) for \(n=2\), and three unoriented traces each with weight \(-1\) for \(n=3\); the two orientations in the latter cases are equal by skew transpose of each integrated block. This prevents inserting an erroneous factor of two in the bubble. Work with labeled exterior waves; no extra Bose factor is added to an already summed trace.

## 2. One-vector bubble

Let the exterior vector be \(V_\mu^b(p)\), \(B=\bar\gamma_\mu\), \(P=\not p\). Set \(W=\not k B(\not k-P)\) with denominators \(k^2,(k-p)^2\). The adjoint trace is \(-C_A\delta_{be}\). The two covariances, signed Wick gaugino vertex and defect vertex carry \((-i)^2(-g)(-ig)=-ig^2\); the connected trace factor is \(-1/2\). Thus the spin-integrated prefactor is \(+ig^2\operatorname{tr}(T^bT^e)/2\), before the rank-one Fierz factor. After Feynman centering, \(k=K+xp\), let \(M^2=x(1-x)p^2\). The angular parts are
\[
 \langle W_1\rangle=\frac{2-d}{d} K^2B - x(1-x)(P B P)_1 .
\]
At \(d=4\), the pole of \(K^2/(K^2+M^2)^2\) is \(-2M^2/[(4\pi)^2\eta]\): decompose it into \(1/(K^2+M^2)-M^2/(K^2+M^2)^2\) before continuing. Together with the scalar double-denominator pole the rank-one residue is \(2x(1-x)(p^2B-p_\mu P)\), or \((p^2B-p_\mu P)/3\) after \(x\)-integration. Multiplication by \(-2(d-4)=4\eta\) gives the finite positive-defect insertion
\[
 -\frac{2 i\hbar g^2 C_A}{3(4\pi)^2}
    \delta_{be}\,\bar\xi(p^2 B-p_\mu P)\Lambda^e .
\]

## 3. Two-vector triangle

Use exterior vectors \(V_\mu^b(p),V_\nu^c(s)\), \(B=\bar\gamma_\mu,E=\bar\gamma_\nu\), and the word \(\not k B(\not k-\not p) E(\not k-\not p-\not s)\). The colored signed prefactor is \(-g^3\operatorname{tr}(T^bT^cT^e)\): \((-i)^3(-g)^2(-ig)=+g^3\) before the Gaussian minus. In each simplex, after centering the denominators, let the three shifted numerators be \(K+a,K+b',K+c'\), with the slashes suppressed. Their averages over the normalized simplex are \((2p+s)/3,(s-p)/3,(-p-2s)/3\). Only two powers of \(K\) yield the first-derivative pole; the three placements are
\[
 \frac{2-d}{d} K^2
   \big[(\not a B E)_1+(B\not b' E)_1+(B E\not c')_1\big].
\]
The middle term uses the rank-one sandwich on \(B\not b'E\). Use \((\not u\not v\not w)_1=(u\cdot v)\not w-(u\cdot w)\not v+(v\cdot w)\not u\). The unit scalar radial residue and this normalized simplex integration give the rank-one pole tensor
\[
 -\frac13\,\mathcal{T}_{\mu\nu}(p,s),\qquad
 \mathcal{T}_{\mu\nu}
   =(p_\mu+2s_\mu)E-(2p_\nu+s_\nu)B
      +\delta_{\mu\nu}(\not p-\not s).
\]
The first shift moments suffice: the lower jets are either odd in \(K\) or UV convergent. Including \(4\eta\) and the prefactor, the finite insertion is \(+4\hbar g^3\mathcal{C}_{bce}\bar\xi\mathcal{T}_{\mu\nu}\Lambda^e/[3(4\pi)^2]\), with \(\mathcal C_{bce}=C_A f_{bce}/2\). No additional factor for exterior exchange is needed because the oriented trace already accounts for both orientations; its tensor and trace both change sign.

## 4. Three-vector box

Fix an oriented ordering of three independently labeled vectors with gamma matrices \(B,E,J\) and colors \(b,c,f\); the defect carries color \(e\). The common phase \((-i)^4(-g)^3(-ig)=+ig^4\) multiplies the Gaussian minus. At the zeroth UV jet let \(A=\not k,\ u=k^2\). The word is \((A B A) E (A J A)\). Expand the two outer factors by \(A B A=2k_\mu A-uB\), \(A J A=2k_\rho A-uJ\); the fourth spherical moment is \(u^2(\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/[d(d+2)]\). Its rank-one mean in the order \(\mu,\nu,\rho\) is
\[
 u^2\left[\left(1-\frac4d+\frac{8}{d(d+2)}\right)
 (\delta_{\mu\nu}J+\delta_{\nu\rho}B)
 +\left(-1+\frac{8}{d(d+2)}\right)\delta_{\mu\rho}E\right].
\]
At \(d=4\) the three coefficients are \(1/3,1/3,-2/3\). The radial UV pole is the standard unit logarithmic residue; it can be extracted by subtracting the zeroth jet with a common positive IR mass as in [the ordinary four-edge residue](nonlinear-scalar-two-vector-bulk-fierz.md). The full unexpanded integral has distinct nonexceptional momentum centers. No zero-momentum massless integral is used.

Sum the three orientations modulo reversal. For the tensor \(\delta_{\mu\nu}J\), the weighted trace is
\[
 \frac{\operatorname{tr}(T^bT^cT^fT^e)+\operatorname{tr}(T^cT^bT^fT^e)
     -2\operatorname{tr}(T^bT^fT^cT^e)}3
 =\frac16\operatorname{tr}\!\left(([T^b,[T^c,T^f]]
                      +[T^c,[T^b,T^f]])T^e\right).
\]
Use cyclicity and transpose of four real skew generators for this equality. For each remaining Lorentz tensor use the permuted expression. As \([T^a,T^b]=-f_{abh}T^h\), two nested commutations restore a plus while the final adjoint metric gives \(-C_A\). Combining the \(-i g^4\) Wick prefactor and \(4\eta\) then gives \(+2i\hbar g^4C_A/[3(4\pi)^2]\) times the **labeled** double-commutator tensor from \([V^\alpha,[V_\alpha,V_\rho]]^e \bar\xi\gamma^\rho\Lambda^e\). The three-box sum cancels for commuting input even though an ordered trace need not vanish.

## 5. Projected restoring term and sign audit

Independently expand the physical equation-of-motion tensor:
\[
 (\nabla^\alpha F_{\alpha\rho})\big|_{V,V^2,V^3}
 =
 \partial^2 V_\rho-\partial_\rho\partial\cdot V
 -g\big(\partial^\alpha[V_\alpha,V_\rho]+[V^\alpha,\partial_\alpha V_\rho-\partial_\rho V_\alpha]\big)
 +g^2[V^\alpha,[V_\alpha,V_\rho]].
\]
The three diagrams above give \(+\hbar\, 2g^2 C_A/[3(4\pi)^2]\) times \(i\bar\xi\gamma^\rho\Lambda^e(\nabla^\alpha F_{\alpha\rho})^e\), including its overall sign in the declared *positive-insertion* convention. In particular this matches the tensor obtained by varying \(S_V\) with \(s_\xi V=-i\bar\xi\gamma\Lambda\): integration by parts gives \(\delta S_V=-\int(\nabla^\alpha F_{\alpha\rho})^e\delta V_\rho^e\). The term \(-\hbar\, 2g^2 C_A S_V/[3(4\pi)^2]\) cancels these three projections when its bracket is added to the same positive insertion. It is one representative for these components, not a uniqueness statement for the finite action.

**Sign audit for the manuscript.** The sign in the displayed formula labeled \(\texttt{eq:bmhv-frontal-xi1}\) is opposite to the sign found here using its displayed \(+\Delta_\xi\), the \(e^{-S_d/\hbar}\) Wick convention, and the fixed \(s_\xi V\) above. The magnitudes and all three non-Abelian tensors agree; the difference is also present in the independently integrated bubble. Equations comparing unamputated Ward correlators must keep track of the exterior fermion orientation and should not be used to silently switch the sign of a positive 1PI insertion. An elementary sign calibration is \(\mathrm{SU}(2)\): use two labeled \(V_1^1\)'s and one \(V_2^2\), and \(\Lambda^2\). Then \(\operatorname{tr}(T^1 T^1 T^2 T^2)=1\), \(\operatorname{tr}(T^1 T^2 T^1 T^2)=0\), and the direct box coefficient of \(i\bar\xi\gamma_2\Lambda^2\) is \(-8\hbar g^4/[3(4\pi)^2]\), while the labeled double commutator coefficient is \(-2\). This note does not edit the manuscript formula or infer the full finite action from these three components.

The [replay](replay-source-free-fierz.js) checks the rank-one bubble, triangle and box tensors, Majorana sign and SU(2) color contractions. The \(\xi\Lambda^3\), antifield and mixed-rigid-ghost channels remain separate. No composite \(Q_1\) follows without matching the normalized Ward complex and source representatives.

[Independent resolution via the graded Ward identity and the transverse propagator](source-free-bmhv-ward-sign-audit.md): the ordered odd external pair accounts for the sign between the tabulated Ward coefficient and the positive 1PI insertion.

[The separate three-gaugino triangle](source-free-bmhv-three-gaugino-fierz.md) has now been checked: the physical local projection vanishes after exterior permutations.
