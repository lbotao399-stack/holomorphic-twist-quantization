# Scalar-source row: ordinary bulk bubbles and one matched output-source graph

> **Correction:** The overall sign of the ordinary B0 graph below is superseded by the [ordered Gaussian recalculation and transverse Ward check](rigid-transverse-ward-b0-correction.md). Other graph entries are unchanged. This correction does not decide the sign of the separate marked cut B.

Pure four-dimensional N=1 SYM, one loop, coefficient linear in the chosen chiral rigid supersymmetry ghost \(\xi\), order \(g^2\), with unrestricted off-shell \(V_\mu^b(p)\Lambda^d(q)\). Same source \(O=\frac12\sum_a\Lambda^{aT}C\Lambda^a\), canonical unsplit standard heat gauge \(\sigma=1\), and positive Euclidean Clifford conventions as in [the cut calculation](xi-one-scalar-heat-cut-row.md). Write \(B=\gamma_\mu\), \(P=\not p\), \(c_{bd}=\operatorname{tr}_{\rm ad}(T^bT^d)\) with \(T^b_{ad}=-f_{abd}\), and \(\mathcal D(k)=\int_\varepsilon^L dt\,e^{-tk^2}\). A dot between entries below denotes a spinor contraction with exterior \(\bar\xi\) and \(\Lambda^d\); it does not denote either a twist projection or use of an equation of motion. All action graphs use the Wick expansion of \(e^{-S/\hbar}\).

## 1. Ordinary bulk: two graphs, before action normalization

In \(S_{\mathrm{int},1}[L]\circ\varphi_L^{-1}\), the bracket with \(O\) needs the bulk \(\xi\Lambda^\ddagger V\) row. At order \(g^2\) with two exterior fields, the one-loop possibilities are two cubics or one quartic. There is no \(\xi\)-linear quartic here. The inverse tree substitution cannot alter the row: its first term beyond the identity raises exterior degree, and the one-point one-loop entries vanish (a single adjoint generator or a contracted antisymmetric curvature). For the two cubics, a \(\Lambda^\ddagger\) can be exterior only at the nonlinear SUSY curvature vertex or ordinary gaugino BRST vertex. In the first case the remaining two vector ends can close with a \(V^3\) vertex. A local \(V^\ddagger Vc\) has only one vector end, and one \(V\Lambda\Lambda\) also has only one vector end. In the second case the ghost can join \(D^\ddagger\) in the nonlinear \(D^\ddagger\xi[V,\Lambda]\) action term; the other edge is a gaugino. The contraction to a \(V^\ddagger\) at a BRST gauge vertex would carry no \(\xi\); the quadratic free SUSY action is already in \(Q\) and is not an interaction vertex.

**A0: two vector edges.** Use the action coefficient, after taking its local bracket with \(O\), \(+g(T^c)^{ae}\bar\xi S^{MN}\Lambda^a V_M^c V_N^e\), where \(S^{MN}=-i[\gamma_M,\gamma_N]/4\). Differentiating twice with respect to the vectors gives the factor 2 from their simultaneous spin and color antisymmetries, canceled by \(1/2\) for the identical vector edges. The second vertex has Wick coefficient \(-ig f_{ceb}\). In its ordered slots \(M,N,\mu\), with momenta \(-k,k-p,p\), the tensor is
\[
 W_{MN\mu}=\delta_{MN}(p-2k)_\mu+
  \delta_{N\mu}(k-2p)_M+\delta_{\mu M}(p+k)_N .
\]
The first contraction with \(S^{MN}\) vanishes. The last two combine to \(S^{M\mu}[(k-2p)_M-(p+k)_M]=-3S^{M\mu}p_M\). The color sum \(\sum_{ce}(T^c)^{ae}f_{ceb}=c_{ba}\); the phase \((-i)(-3i/4)\) is negative. The W coefficient is the Wick coefficient of the ordinary vertex, whereas the first vertex is inserted as an action variation; using Wick minus at both ends without the minus from \(-\hbar\log\langle e^{-S/\hbar}\rangle\) reverses the sign. Thus
\[
 \{S_{1,A0}^{(0)},O\}_{\xi V\Lambda}
    = -\frac34 g^2c_{bd}\,\bar\xi[B,P]\Lambda^d\,I_{\varepsilon,L}(p).
\]

**B0: ghost to auxiliary antifield.** The external \(\Lambda^\ddagger\) belongs to the ordinary gaugino BRST vertex. To fix the sign, apply the local bracket to that external, uncontracted vertex index. The source cross term at \(y\) is
\(+g(T^h)^{ad}c^h(y)\Lambda^d_i(y)C_{ij}\Lambda^a_j(y)\), with no half. Multiply by the Wick vertex \(-g(T^b)^{ha}\bar\xi B\Lambda^a(z)D^\ddagger_h(z)V_\mu^b(z)\), taking the internal gaugino color to be identified by its propagator. Move the external odd \(\Lambda^d\) through the internal gaugino at \(y\), the gaugino at \(z\), and the auxiliary antifield at \(z\). The resulting minus cancels that Wick minus. The two Wick pairs in the remaining order \((c,\Lambda_y,\Lambda_z,D^\ddagger)\) are nested, with sign plus. In the orientation \(e^{ik(y-z)}\), \((CP_F(k))^T=i\not k\,\mathcal D(k)\); the odd ordered \(c(y)D^\ddagger(z)\) edge is \(-i\mathcal D(p-k)\). Together with the color sum \(\sum_{a,h}(T^h)^{ad}(T^b)^{ha}=-c_{bd}\), the numerator is \(-g^2c_{bd}\bar\xi B\not k\Lambda^d\). There is no identical-line symmetry factor. The change of variables \(k\mapsto p-k\) preserves the two-edge measure, so this graph is
\[
 \{S_{1,B0}^{(0)},O\}_{\xi V\Lambda}
    = -\frac12 g^2c_{bd}\,\bar\xi BP\Lambda^d\,I_{\varepsilon,L}(p).
\]
This uses a local, not heat-smeared, bracket. Directly dropping the damping of the separate Stage 29 cut graph would require UV regularization; the bulk computation uses its own two-line integral.

The Gaussian integral for both graphs is
\[
 I_{\varepsilon,L}(p)=(4\pi)^{-2}\int_\varepsilon^Ldt\int_\varepsilon^Lds\,
 (t+s)^{-2}e^{-ts p^2/(t+s)} .
\]
The scalar integral at \(p=0\) is \((4\pi)^{-2}\log((L+\varepsilon)^2/(4L\varepsilon))\). Replacing the exponential by 1 has error bounded by \((4\pi)^{-2}p^2\int_0^Ldt\int_0^Lds/(4(t+s))=(4\pi)^{-2}p^2 L\log2/2\). Minimal subtraction of \((4\pi)^{-2}\log(1/(\varepsilon\mu^2))\) gives the local factor \((4\pi)^{-2}(\log(L\mu^2)-\log4)\). This is an ordinary bulk graph result, not the full finite QME-restoring Hamiltonian.

## 2. A separate ordinary output-source graph and its finite regulator difference

Let \(F_O=s_0O\). Its nonlinear curvature part contains the same local cubic \(g(T^c)^{ae}\bar\xi S^{MN}\Lambda^a V_M^cV_N^e\). Couple an arbitrary local source to this part of \(F_O\). The ordinary marked contraction with the unmarked \(V^3\) vertex is precisely the A0 integrand **without** an antifield bracket: the output gaugino is a spectator at the marked vertex. Translation invariance fixes the momentum between the two vector vertices to \(p\), not \(p+q\); \(q\) is carried by the spectator at the marked source. This identifies the A0 heat graph in the negative output-source part \(-\zeta_L(s_0O)\) of \([s_0,\zeta_L]O\), with an equal coefficient and opposite sign, at finite \(L,\varepsilon\), in the ordinary one-loop source expansion. If one separately renormalizes the source and action, their counterterm contributions still need to be kept. There is no similar identification here for B0.

For this ordinary source graph alone in BMHV, the two contracted vector indices may be \(d\)-dimensional, but the first term \(\delta_{MN}S^{MN}\) is exactly zero and the other two force the remaining contracted momentum to \(p_M\). Since \(p,\mu\) are physical there is no evanescent Clifford dimension factor. Use nonzero \(p\), \(L\to\infty\) and matching at fixed tree field coordinates. The scalar bubble is \((4\pi)^{-2}(2-\log(p^2/\mu^2))\) in uniform four-dimensional \(\overline{\rm MS}\). For the heat integral write \(x=t/(t+s)\). The lower bound is \(t+s\ge\varepsilon\max(1/x,1/(1-x))\), and the corresponding exponential-integral argument is \(\varepsilon p^2\max(x,1-x)\), uniformly bounded away from zero in units of \(\varepsilon p^2\). Thus its finite heat-minus-DR scalar difference is
\[
 (4\pi)^{-2}\left[-\gamma_E
     -2\int_0^{1/2} dx\,\log(1/x)\right]
   = -(4\pi)^{-2}(\gamma_E+1+\log2).
\]
In particular, at fixed tree field coordinates, the finite output-source difference from this **single independent** graph is
\[
 +\frac{3g^2c_{bd}}{4(4\pi)^2}
       (\gamma_E+1+\log2)\,\bar\xi[B,P]\Lambda^d .
\]
Only the \(VV\) covariance is involved so this selected comparison is insensitive to the covariant \(\sigma\) interpolation. It is not a gauge map for the other graphs.

## 3. Remaining entries

The curvature derivative source has two ordinary triangle families, with respectively two \(V\Lambda\Lambda\) vertices and one \(V\Lambda\Lambda\) plus one \(V^3\). The auxiliary \(D\Lambda\) term can instead feed a vector leg through the mixed \(DV\) covariance at \(\sigma=1\), even when \(D\) has no physical interaction in pure SYM; this mechanism is absent at \(\sigma=0\). At the marked source endpoint the atlas gives the identity \(\langle D(k)V_\rho(-k)\rangle_\sigma=-\sigma k_\rho\mathcal D(k)=\langle i\sigma\partial\cdot V(k)\,V_\rho(-k)\rangle_\sigma\), a reduction for that contraction, not a substitution for the auxiliary field in the BV complex. Match these source graph families, their antifield/EOM completion, the gauge transport, and the normalized action independently before inferring any complete off-shell \(s_1\). No projection to the physical \(Q_1\) is made here.
