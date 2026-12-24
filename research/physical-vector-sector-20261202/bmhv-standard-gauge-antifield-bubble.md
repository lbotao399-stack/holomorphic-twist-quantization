# A matched BMHV–Costello bulk antifield graph in the standard gauge

> **Correction:** The overall sign of the ordinary B0 graph below is superseded by the [ordered Gaussian recalculation and transverse Ward check](rigid-transverse-ward-b0-correction.md). Other graph entries are unchanged. This correction does not decide the sign of the separate marked cut B.

Scope: the selected pure-SYM \(\xi^1 g^2\) bulk \(\Lambda^\ddagger V\) row, bracketed with \(O=\tfrac12\Lambda^TC_d\Lambda\). Not a quantum chain equivalence of the two gauges or a complete \(s_1\). Here \(\xi\) is the commuting chiral ghost chosen so that \(\bar\xi\gamma_5=\bar\xi\), \(B=\bar\gamma_\mu\), \(P=\not p\), and \(c_{bd}=\operatorname{tr}_{\rm ad}(T^bT^d)\). The underlying Majorana transformation is the one in [the BMHV action at C135](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/9cb1760052a356270c5bff8222100d2d30db4e4e/article_current/sec2_primer.tex#L492-L502). Use its positive Euclidean Clifford and \(e^{-S/\hbar}\) conventions.

## 1. Continue the gauge fermion before restricting the Clifford algebra

Before eliminating \(B'\), take the **full-\(d\)** continuation
\[
\Psi_{\sigma,d}=-\int c'_A\,[\,\partial^M V_M^A+i\sigma D^A+(1-\sigma^2)B'^A/2\,].
\]
All components of the derivative and vector are retained. The antifield shifts are \(V^{M\ddagger}\mapsto V^{M\ddagger}+\partial^M c'\) and \(D^\ddagger\mapsto D^\ddagger-i\sigma c'\), plus the two nonminimal shifts from the same fermion. The \(\xi\)-linear gaugino–antighost term is obtained from
\[
 (-i\bar\xi\gamma_M\Lambda)V^{M\ddagger}
       +(\bar\xi\gamma_5\gamma^M\nabla_M\Lambda)D^\ddagger.
\]
Integrating the first shift by parts and substituting the second gives
\[
 i[(1-\sigma)\bar\xi\gamma^M\partial_M\Lambda
       -\sigma\bar\xi\gamma^M(\nabla_M-\partial_M)\Lambda]\,c'.
\]
Here \(\gamma_5\) already acts on the constant exterior \(\bar\xi\) on **its left**. We never commute it through a \(\gamma^M\). In particular the free mixing vanishes also for \(M\) in the hat directions at \(\sigma=1\). A barred-only divergence in \(\Psi_{\sigma,d}\) would give a different gauge and would not justify this cancellation. The interacting \(c' V\Lambda\) term survives at \(\sigma=1\). The separate ordinary \(c'Dc\) term from the BRST variation of \(D\) also remains. Under the C135 sign changes both the adjoint connection term and the adjoint BRST vertex change sign together. Their product in the graph below does not change.

The free \(c,c'\) covariance at \(\sigma=1\) is \(1/k^2\). In unshifted endpoint notation the effective \(c,D^\ddagger\) covariance is \(-i/k^2\), which follows by the substitution \(D^\ddagger=-ic'\) on the contracted endpoint. Do not use this covariance *and* the shifted interaction for the same contraction. The bosonic \(VV\) covariance stays \(\delta_{MN}/k^2\) by the free shear \(D_\sigma=D_0-i\sigma B'\); the gaugino covariance is unaffected by the canceled free \(\xi\) term. The change of gauge fermion acts canonically on the classical dimensionally continued master-equation defect; it does not erase its \(\xi^1\) cubic Fierz term. No claim about restored finite Ward identities is made from the free cancellation.

## 2. A finite matching entry fixed by an ordinary bubble

The ordinary \(\sigma=1\) antifield graph B0 contains a \(\Lambda^\ddagger c\Lambda\) BRST vertex and the nonlinear \(D^\ddagger\xi V\Lambda\) vertex. The former supplies the uncontracted gaugino antifield, the latter the exterior \(V_\mu^b(p)\). There is one ghost-to-auxiliary-antifield edge and one Majorana edge. The local bracket with \(O\) replaces the exterior antifield by the differentiated scalar source, producing no Majorana half. The signs are those of [the ordered B0 Wick contraction](xi-one-scalar-heat-bulk.md#1-ordinary-bulk-two-graphs-before-action-normalization); in particular the two odd propagator factors and the trace \(c_{bd}\) leave the stripped numerator \(-\bar\xi B\not k\Lambda\). In full \(d\) dimensions the hat part of \(\not k\) is odd with physical exterior \(p\) and integrates to zero. There is no hidden trace factor of \(d\). By \(k\mapsto p-k\), the stripped graph is exactly \(-\tfrac12 BP\) times the symmetric two-edge scalar bubble. It is absent in Lorenz BMHV at \(\sigma=0\) because the ghost-to-\(D^\ddagger\) endpoint is absent.

At \(p^2>0\) and \(L=\infty\), the BMHV graph uses the four-dimensional \(\overline{\rm MS}\) value \((4\pi)^{-2}[2-\log(p^2/\mu^2)]\). The heat graph uses the same two-edge integral with both Schwinger lower endpoints equal to \(\varepsilon\). Removing \((4\pi)^{-2}\log(1/(\varepsilon\mu^2))\), the heat scalar bubble differs by \(-(\gamma_E+1+\log2)/(4\pi)^2\): with fraction \(x\) the lower total proper time is \(\varepsilon\max(x^{-1},(1-x)^{-1})\), and the integral of its dimensionless logarithm is \(1+\log2\). The finite **heat minus standard-gauge BMHV** result for this ordinary bulk graph is
\[
  +\frac{g^2 c_{bd}}{2(4\pi)^2}
        (\gamma_E+1+\log 2)\,\bar\xi BP\Lambda^d .
\]
This is an explicit finite antifield-sector entry before bulk finite normalization. In both regulators the diagrams actually exist with the same gauge fermion. It does not equal the full quantum Lorenz-to-standard-gauge transport, because that transport also contains the composite descendants, the classical defect contacts, and finite bulk/field choices. In particular comparing HK \(\sigma=1\) B0 to zero in DR \(\sigma=0\) would conflate regulator and gauge.
