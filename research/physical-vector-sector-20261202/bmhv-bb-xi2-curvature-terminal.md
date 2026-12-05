# Repair of the local \(g^2t^2\) BMHV \(bb\) Ward check

Use the manuscript shifted Feynman-gauge action, weight \(e^{-S_d/\hbar}\),
\(d=4-2\epsilon\), and positive Euclidean Clifford relation.
Write \(O_b=\kappa^{AB}\widehat f_A(t)\widehat f_B(t)/16\),
\(\widehat f_A(t)=\bar f_{++,A}+2it\theta_A\),
\(\xi=t\xi_0\), \(\xi_0=(-1,0,0,0)^T\), \(\theta=\lambda^{\ddagger-}\).
Let \(K=g^2 C_{\rm adj}/(4\pi)^2\). In the antifield row denote
the external momenta of \(\theta\) and \(\bar\lambda\) by \(p,q\),
respectively; \(\rho=p+q\) is the transfer.
Write the barred linear curvature as \(f^{(1)}(r)=iL_\mu(r)V^\mu(r)\)
and \(E(r;\bar\lambda(q))=i r_{+\dot a}\bar\lambda^{\dot a}(q)\).
The conventions imply \(E(r;\bar\lambda(q))=e_+\bar{\not r}\lambda(q)\),
where \(e_+\) selects the first chiral component.

## 1. Ordered \(c'\lambda\) vertex: the previous sign was reversed

In the **action** the mixing comes from
\((-i\bar\xi\gamma^M\lambda)\partial_M c'\), as printed in
[the tree Ward check](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec2_primer.tex).
Both \(\lambda\) and \(c'\) are odd, and \(\xi\) is commuting.
Thus in the Wick-slot order used in
[the previous calculation](bmhv-bb-xi2-mixing.md) it is
\[
 +i(\partial_M c')\bar\xi\gamma^M\lambda .
\]
For \(c'(-\ell),\lambda(\ell)\), its **action** Fourier coefficient
is \(+\bar\xi\not\ell\), and its ordered expansion rule is
\(-\bar\xi\not\ell\), consistent with the tree diagram in the article.
The prior write-up used the action minus sign in the reordered slots.
The Wick pairing and scalar integral are unchanged. The surviving
mixing cycle is
\[
 {\cal A}_{\rm mix}=+\frac{iK}{12}\theta(p)E(p+2q;\bar\lambda(q)).
\]
Its companion, with the mixing next to the marked gaugino, still
vanishes by the rank-one hat projection.

## 2. The omitted ordinary rigid-curvature antifield terminal

The earlier marked census omitted \(-g C_{DAB}(S^{MN}\xi)\,
V_M^A V_N^B\lambda_D^\ddagger\). It is a trivalent action
vertex, even though the analogous linear-curvature antifield
terminal has only one field leg and lies on a bridge.
The live graph has the following ordered momenta:
\[
\begin{array}{c|l}
 H_f^{(1)} f^{(1)} & \lambda_A(k),\,V_\mu^A(\rho-k)\\
 -g C(S\xi)VV\lambda^\ddagger &V_\mu^A(k-\rho),\,V_\nu^B(q-k),\,\theta_D(p)\\
 \tfrac{g}{2} C V\lambda^T C_d\gamma\lambda
   &\lambda_A(-k),\,V_\nu^B(k-q),\,\lambda_F(q)
\end{array}
\]
The marked derivative is \(2e_+\Gamma^m\hat k_m\) with \(t\) stripped;
the second power of \(t\) comes from the ordinary curvature terminal.
The two vector exchanges double that terminal. Linearizing the
Majorana current in its exterior gaugino cancels its \(1/2\).
The two action expansion signs cancel each other and there is no
odd Wick crossing. Colour is \(C_{DAB}C_{ABF}=C_{\rm adj}\delta_{DF}\).
The source vector is barred. A hat index on the other vector would
give \((S^{\mu m}\xi)_-\) with a rank-one hat bilinear at the terminal,
hence zero. With both vectors barred, the hat-even spin numerator
is \(\hat k^2 e_+\bar\gamma^\nu\); the other term with one hat loop
momentum integrates to zero. The scalar prefactor before the spin
matrix and loop integral is \(2i(-i)(-2)g^2 C_{\rm adj}
=-4g^2 C_{\rm adj}\). Here the three factors come from the two
source derivatives, the ordered fermion covariance, and the
linearized rigid-curvature terminal, respectively. In particular
\(S^{\mu\nu}=-i[\bar\gamma^\mu,\bar\gamma^\nu]/4\) still contains
its own \(i\).

The denominators are \(k^2(k-q)^2(k-\rho)^2\). After the Feynman
shift, the normalized simplex mean of \(\rho-\bar k\) is
\(r=(2p+q)/3\); the finite radial integral of the hatted numerator
is \(-1/[2(4\pi)^2]\). The four-dimensional spin identity, with the
appendix conventions, is
\[
 L_\mu(r)(S^{\mu\nu}\xi_0)_- e_+\bar\gamma_\nu
 =2i e_+\bar{\not r}.
\]
It is checked on all four coordinate vectors in the accompanying
[replay](replay-bmhv-bb-curvature-terminal.py). Including the two source markings and \(1/16\) gives
\[
 \boxed{{\cal A}_{\rm curv}=
 \frac{iK}{6}\theta(p)E(2p+q;\bar\lambda(q)).}
\]
A putative bubble with this terminal and a nonlinear composite mark
would require either an exterior physical momentum in the linear
hat derivative (zero) or one barred and one hat vector at the
terminal (zero). A rigid \(V\lambda^\ddagger\) or \(D\lambda^\ddagger\)
with exterior antifield has only one internal end, and cannot be
another primitive marked loop.

## 3. Corrected comparison at arbitrary local transfer

In units \(iK\), set \(A=(\partial_{+\dot a}\theta)\bar\lambda^{\dot a}\),
\(B=\theta E\). The source-antifield bubble, surviving mixing, and
rigid-curvature triangle give, respectively,
\[
 -B/2,\qquad (A+2B)/12,\qquad (2A+B)/6 .
\]
Thus the corrected marked sum is
\[
 \boxed{iK(5A-2B)/12.}
\]
The primitive bulk defect is zero in this projection by the
[separate bulk analysis](bmhv-bb-xi2-bulk-and-bubble.md).
The \(A\) coefficient is exactly the \(+5/12\) required by the
[two-gaugino local Ward check](bmhv-bb-xi2-ward.md) with the
Stage 36 field row; the \(B\) coefficient, which the Ward test
does not constrain, independently agrees with the projected
Stage 36 class-plus-primitive candidate. No total derivative was
discarded. This repairs the reported discrepancy in this two-leg
projection. It does not establish higher coupling orders, other
ghost/antifield rows, or a global finite source-matching theorem.

## 4. Independent two-triangle check of the \(t^1g^2\) field row

For this section \(p\) is the exterior vector momentum, \(V\) its
polarization, and \(q\) the gaugino momentum. Define \(T_1=i(L(p)\cdot V)E(p)\),
\(T_2=i(L(p)\cdot V)E(q)\), and \(T_3=-i(L(q)\cdot V)E(q)\).
For the two-current triangle, the internal legs from the mark
are \(\lambda(k),V(\rho-k)\). The first current emits \(V(p)\)
and passes \(\lambda(k-p)\) to the second current, which emits
\(\bar\lambda(q)\). Its ordered color product is
\(C_{ADB}C_{BAF}=C_{\rm adj}\delta_{DF}\), with exterior vector
colour \(D\). The two hat-even slash choices give
\[
 -2i g^2C_{\rm adj}\hat k^2 e_+
 (2V\cdot k-\bar{\not V}\bar{\not p})\,\bar{\not L}(\rho-k).
\]
Here and below the displayed numerator is for one marking.
The scalar term drops because \(e_+\bar{\not L}(u)=0\) for every
barred \(u\). Anticommuting the remaining slash matrices and using
\(p\cdot L(r)=-r\cdot L(p)\) rewrites its normalized numerator
in terms of \(L(r)\cdot V\,E(p)-p\cdot L(r)E(V)\).
This is \((L(p)\cdot V)E(r)\) by the two-component Schouten
identity. The mean \(r=(p+2q)/3\), the radial factor
\(-1/[2(4\pi)^2]\), and two markings give
\(K(4T_1/3+8T_2/3)/16\).

For the three-vector triangle the three-vector terminal receives
momenta \(a=k-\rho\), \(b=q-k\), and \(p\), and emits \(V(p)\).
Its action tensor divided by \(ig C_{ABD}\) is
\(\delta_{\mu\sigma}(a-p)_\nu+\delta_{\mu\nu}(b-a)_\sigma+
 \delta_{\nu\sigma}(p-b)_\mu\), with \(\mu,\nu,\sigma\) the
indices of \(a,b,p\), respectively. The source vector contracts
\(L(\rho-k)_\mu\); the ordinary gauge current receives the
\(\nu\) leg and emits \(\bar\lambda(q)\). For \(\nu\) barred,
the loop hat slash pairs with the marked hat derivative; for
\(\nu\) hatted, the first tensor contributes
\((L(\rho-k)\cdot V)\hat k_\nu\), and moving its \(\gamma_5\)
past the loop barred slash supplies a minus. Their sum reduces to
\[
 2i g^2C_{\rm adj}\hat k^2 e_+
 \big[-(L(\rho-k)\cdot V)(2\bar{\not p}+\bar{\not q})
       +2(p\cdot L(\rho-k))\bar{\not V}\big].
\]
The term proportional to \(\bar{\not L}\) vanishes; also
\((\rho-k)\cdot L(\rho-k)=0\). The mean is \((2p+q)/3\) in
this routing. The same Schouten identity and radial integral
give \(K(8T_1/3+8T_2/3-2T_3/3)/16\). Together with the
hat bubble \(-4KT_2/16\), this reproduces the Stage 36
field polynomial including both Ward-sensitive coefficients.
No helicity, on-shell, or zero-transfer restriction enters
these manipulations.
