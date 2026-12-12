# The four auxiliary cuts and complete primitive two-vector cut sum

Use the pure semisimple vector multiplet, \(O=\Lambda^TC\Lambda/2\), chiral \(\xi\), and unshifted canonical standard gauge as in the [seven-family census](nonlinear-scalar-two-vector-nonadjacent-cut.md). Set \(B=\bar\gamma_\mu,\ E=\bar\gamma_\nu,\ \mathcal C_{bce}=\operatorname{tr}_{\rm ad}(T^bT^cT^e)\), and strip \(i\hbar g^3\mathcal C_{bce}\bar\xi(\cdot)\Lambda^e\). Let \(x\) be the source, \(z\) the rigid \(D^\ddagger\xi V\Lambda\) vertex carrying \(V_\mu^b(p)\), \(w\) the vertex carrying \(V_\nu^c(s)\), and \(y\) the vertex carrying \(\Lambda^e(q)\). The source carries \(-r\), \(r=p+s+q\). Compute the assignment with \(b\) at \(z\) and then subtract the exchanged assignment, using the antisymmetric color trace. The gauge-dependent edges \(c-D^\ddagger\) and \(c-V^\ddagger\) are not set to zero.

## 1. The two cycles with a gaugino BRST vertex

The ghost between the ordinary gaugino BRST vertex \(G\) at \(y\) and rigid auxiliary vertex at \(z\) can first be contracted by the [odd Gaussian check of the one-vector cut](scalar-cut-prescription-conversion.md). In the order \(\theta_y\Lambda_y(\bar\xi B\Lambda_z)\), where \(\theta=\Lambda^\ddagger\) is even, the factor is \(+ig^2(T^h)^{ae}(T^b)^{hf}\), before the scalar ghost profile. Inserting the second vector on the fermion line gives color
\[
 \sum_{a,h,f}(T^h)^{ae}(T^b)^{hf}(T^c)^{fa}
       =-\operatorname{tr}_{\rm ad}(T^eT^bT^c)=-\mathcal C_{bce}.
\]
This uses \((T^h)^{ae}=-(T^e)^{ah}\).

* **\(O-G\) cut.** Take the oriented phase \(e^{ik(w-z)}\) on the ordered \(\Lambda_z\Lambda_w\) covariance, with numerator \(+i\not k C^{-1}\); the \(\Lambda_w\Lambda_x\) phase is \(e^{i(k+s)(x-w)}\) with the same orientation. The ordinary skew Feynman insertion is \(-P_F(gCE T^c)P_F\), giving \(+g\not k E(\not k+\not s)C^{-1}T^c\). Its right \(C^T=-C\) from the source gives the remaining minus; the two source placements cancel the \(1/2\). Multiplication by the Schur phase and the color minus leaves the stripped numerator \(B\not k E(\not k+\not s)\). The ghost phase is \(e^{i(k-p)(z-y)}\), and the cut phase is \(e^{i(k-p-q)(y-x)}\).
* **\(G-F\) cut.** The branch rooted at \(w\) inserts \(U^TC=-gCE T^c P_F C=+igCE T^c\not k\), with direction \(e^{ik(w-x)}\) and full transpose on position-dependent kernels. The other fermion edge has \(P(z,x)=+i(\not k+\not r)C^{-1}\) with phase \(e^{i(k+r)(x-z)}\). Since \((CE\not k)^T=-C\not k E\) and \((T^c)^T=-T^c\), the product \(P(z,x)(U^TC)^T\) gives \(-g(\not k+\not r)\not k E T^c\). This has the same two prefactor signs as the adjacent row, yielding the stripped numerator \(B(\not k+\not r)\not k E\). The ghost phase is \(e^{i(k+r-p)(z-y)}\), and the cut phase is \(e^{i(k+s)(y-w)}\).

Thus going from the first cut location to the second moves \(E\) outside the two slashes; the angular coefficients after exchange are \(-1/2,+1\), respectively, using \(\langle\not k E\not k\rangle=-k^2 E/2\) in four dimensions.

## 2. The two cycles with a vector BRST vertex

Keep the action order \(S_U=g(T^c)^{ih} V^{\ddagger}_{\nu,i}c^h V_\nu^c\); it is \( -g(T^c)^{ih}c^h V_\nu^c V^{\ddagger}_{\nu,i}\) before reordering the two odd fields. Write \(S_{\rm aux}=g(T^b)^{hf}(\bar\xi B\Lambda^f)D^\ddagger_h V_\mu^b\), with the indicated order. The canonical cut is the same BV contraction as \(\Delta_K=-\sum_\Phi(-1)^{|\Phi|}\partial_{\Phi^\ddagger}\partial_\Phi\). At fixed cut location its signed Wick coefficient is independent of which scalar cut profile multiplies it.

**\(O-G\) cut with \(U\) on the ghost path.** The source–BRST bracket supplies \(+g(T^h)^{ae}c^h\Lambda_{\mathrm{ext},i}^e C_{ij}\Lambda_{x,j}^a\); the ordinary \(U\) and auxiliary action vertices each carry a Wick minus. The resulting odd order is
\[
 (c_y,\Lambda_{\rm ext},\Lambda_x,V^\ddagger_w,c_w,\Lambda_z,D^\ddagger_z).
\]
Moving \(\Lambda_{\rm ext}\) to the right gives \(-1\). Pair \(c_y,V^\ddagger_w\) across \(\Lambda_x\), then \(c_w,D^\ddagger_z\) across \(\Lambda_z\), both with \(-1\). The total Grassmann sign is \(-1\). Orient the ordinary last fermion by \(e^{ik(x-z)}\); the transposed source contraction is \((C P_F(k))^T=+i\not k\). The ghost–auxiliary phase is \(e^{i(k-p)(z-w)}\) with coefficient \(-i\), and the ghost–vector-antifield phase is \(e^{i(k-p-s)(w-y)}\) with coefficient \(+i(k-p-s)_\nu\). The phases and odd sign give \(-i\). The raw color sum is
\[
 \sum_{a,h,j}(T^h)^{ae}(T^c)^{hj}(T^b)^{ja}
 =-\operatorname{tr}_{\rm ad}(T^e T^c T^b)=+\mathcal C_{bce}.
\]
Thus the numerator is \(-B\not k(k-p-s)_\nu\), with cut phase \(e^{i(k-r)(y-x)}\). In the zeroth jet its angular coefficient is \(-1/4\).

**\(U-F\) vector cut.** Now both source legs go through ordinary fermion covariances. In the direct formula the cross bulk bracket enters with a minus, and the remaining auxiliary action vertex has a Wick minus. Hence the relative Wick term is \(+\{S_U,S_F\}_K S_{\rm aux} O\). For even \(V\), \(\Delta_K\) contributes \(-\partial_{V^\ddagger}\partial_V\). Using the \(V^\ddagger c\) order in \(S_U\) and the full Majorana linearization in \(S_F\), the cut term before the auxiliary vertex is \(-g^2(T^c)^{ih} c^h\,\psi^T CE T^i \Lambda_{\rm ext}\), with the scalar \(K\) omitted. The same relative sign at finite scale follows from pulling back \(-\Delta_{\widetilde K_L}O\): the two ordinary tree branches contribute the two signed action insertions, and the even-field canonical cut has the indicated \(-\partial_{V^\ddagger}\partial_V\) convention before the overall \(-\Delta\). Equivalently this is the same signed contraction on the ring through \(O\), with no bulk bridge.

After multiplying by the auxiliary vertex the odd order before contracting is \((c_w,\psi,\Lambda_{\rm ext},\Lambda_z,D^\ddagger_z,\Lambda_{x,1},\Lambda_{x,2})\). Moving \(\Lambda_{\rm ext}\) across four odds and contracting \(c_w,D_z^\ddagger\) across two odds both have sign \(+1\). In the remaining order \((\psi,\Lambda_z,\Lambda_{x,1},\Lambda_{x,2})\) contract across the source with coefficient \(-P_\psi C P_z^T\) in the \(\psi,z\) indices: the two Wick pairings contribute equally against the antisymmetric \(C\), canceling \(1/2\). In the spin chain read from \(\bar\xi B\) this is \(-P_z C^T P_\psi^T CE\). Take \(P_z=+i\not k C^{-1}\) with phase \(e^{ik(x-z)}\), \(P_\psi=-i(\not k-\not r)C^{-1}\) with phase \(e^{i(k-r)(y-x)}\); these are opposite physical orientations at the source. Their spin product gives \(+\not k(\not k-\not r)E\). The ghost component \(-i\), with phase \(e^{i(k-p)(z-w)}\), multiplies the action \(-g^3\). The color sum \(\sum_{i,h,a}(T^c)^{ih}(T^b)^{ha}(T^i)^{ae}=-\operatorname{tr}_{\rm ad}(T^cT^bT^e)=+\mathcal C_{bce}\). Therefore the numerator is \(B\not k(\not k-\not r) E\), with a vector cut of phase \(e^{i(k-p-s)(w-y)}\). Its angular coefficient is \(+1\).

## 3. Proper-time integrals and sum

For each assignment above the three ordinary lines have scalar \(P_{0,L}(k+a_j)\) and the cut has \(K_L(k+a_0)\), where the shifts \(a_j,a_0\) are exactly those in the phases. Multiply these four factors by its displayed numerator, integrate \(d^4k/(2\pi)^4\), and subtract the swapped assignment. This is an exact off-shell integral formula. For the Gaussian evaluation define \(T=L+\sum_jt_j\), \(\bar k=-(La_0+\sum_j t_j a_j)/T\); a pair of loop momenta in the numerator is replaced by \(\bar k_i\bar k_j+\delta_{ij}/(2T)\). The measure is \(T^{-2}d^3t/(4\pi)^2\) on \([0,L]^3\) times \(\exp[-La_0^2-\sum_jt_j a_j^2+T\bar k^2]\). The direct-UV version uses \(P_{\varepsilon,L}\) and the difference \(K_\varepsilon-K_0\) on the same cut. Neither prescription requires \(r=0\) at the outset.

For the degree-zero jet all four numerators are homogeneous quadratic in \(k\), and all three ordinary lines retain their scalar profiles, including the ghost–antifield edges. Thus in the normalization of the [curvature calculation](nonlinear-scalar-two-vector-nonadjacent-cut.md) their residues before the common, finite cut radial factor are
\[
 \begin{array}{c|r}
 \text{auxiliary cut family} & \text{angular coefficient}\\ \hline
 O,G,B_{\rm aux},F,\ O-G\ {\rm cut} & -1/2\\
 O,B_{\rm aux},G,F,\ G-F\ {\rm cut} & +1\\
 O,G,U,B_{\rm aux},\ O-G\ {\rm cut} & -1/4\\
 O,B_{\rm aux},U,F,\ U-F\ {\rm cut} & +1
 \end{array}
\]
Their sum \(5/4\) adds to the curvature subtotal \(7/4\). The **complete primitive cut sum** for this source and external field degree is therefore \(3\log(32/27)\) in the finite-scale dressed-cut convention, and \(3\log(3/4)\) in the direct-UV convention, after stripping \(i\hbar g^3\mathcal C_{bce}\bar\xi[B,E]\Lambda^e/(4\pi)^2\). Their difference is \(3\log(128/81)\). The [replay](replay-two-vector-auxiliary-cuts.js) checks independent Clifford angular sums, the three color signs and the Grassmann orders. No claim here that the regulator-specific cuts alone give the restored \(s_1O\); the ordinary source commutator, bulk contact terms and finite restoration must still be matched.
