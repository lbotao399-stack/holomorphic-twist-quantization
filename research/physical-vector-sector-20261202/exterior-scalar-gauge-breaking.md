# Direct scalar-current gauge Ward defect with external charged matter

Compute the local positive one-loop gauge-ghost defect at \(\hbar g^3\) with exterior \(c(p),\bar\phi(q),\phi(-p-q)\) in massless Abelian \(\mathcal N=1\) matter with \(W=0\), common physical \(\sigma=1\) gauge. Retain \(D,B',F,\bar F\), use Majorana fermions and the sterile partner in DR. Let \(a=ge_i\) for the exterior flavor in an anomaly-free collection. Normalize the defect by
\[
  \frac{i\hbar a^3}{(4\pi)^2}c\,p\cdot(p+2q)\bar\phi\phi .
\]
The classical \(V\bar\phi\phi\) coefficient is \(-a(p+2q)_\nu\) for vector momentum \(p\), so \(s_gV_\nu=-ip_\nu c\) fixes the sign of this normalization. Do not identify the result with an anomaly trace: it is a diagonal flavor coefficient. The momenta are physical and nonexceptional before cutoff removal.

## 1. Direct BMHV diagram

The only bare BRST defect is the sterile kinetic mixing. At one loop a primitive containing its three-valent vertex must have the ghost exterior; otherwise that vertex has three internal slots, which exceeds the two slots per vertex of a 1PI ring. The two exterior scalars must each come from a gauge Yukawa for the defect to reach the internal physical matter fermion. Neither a scalar seagull nor an auxiliary or vector bubble can accept the two sterile fermionic ends. With no superpotential and no interacting Abelian Faddeev–Popov ghost there is no other such primitive. In particular the ordinary matter gauge antifield with exterior ghost and antifield has just one remaining dynamical slot and cannot itself be a primitive 1PI correction.

Let \(r=k,\ s=k-p\) on the split fermion and \(\ell=k+q\) on the gaugino spectator for \(\bar\phi\) on the left. The [signed sterile propagator insertion](sterile-matter-gauge-breaking-gaugino.md) is \(+a\hat k^2 J\not p C_d^{-1}/(r^2s^2)\), \(J=P_L-P_R\). In the scalar effective action take the variation of the Majorana gaugino determinant,
\[
 -\tfrac12\operatorname{Tr}(P_\Lambda U P_\Delta U^T),\qquad
 U=C_dY,\quad P_\Lambda=-i\not\ell C_d^{-1}/\ell^2 .
\]
The left conjugate scalar selects \(Y_L=-i\sqrt2 a\,\bar\phi P_L\), the right scalar \(Y_R=+i\sqrt2 a\,\phi P_R\). The \(-\) from \(U^T=-Y^TC_d\), together with the displayed \(-1/2\) and the gaugino phase, gives \(-ia/2\) before the two Yukawas and trace. Their product contributes \(2a^2\), and \(\operatorname{tr}(\not\ell\,P_L J\not p\,P_R)=2\bar\ell\cdot p\). Reversing the scalar order changes \(J\)'s eigenvalue, but \(k\mapsto p-k\) then reverses the spectator slash, so the second cyclic order has exactly the same contribution. The complete signed numerator is
\[
    -4ia^3\hat k^2(k+q)\cdot p
\]
over \(k^2(k-p)^2(k+q)^2\), with the left exterior ghost restored. No gaugino hat can enter the physical trace. On the Feynman simplex \(x_0+x_1+x_2=1\), the barred shift sends \(\ell\) to the shifted integration variable plus \(x_1p+(1-x_2)q\). The odd term integrates to zero. The pair of hat momenta has residue \((d-4)/4\) times the scalar double-denominator pole, hence \(-1/[2(4\pi)^2]\) in the normalized simplex average. This uses full \(d\)-dimensional angular integration. As \(\langle x_1\rangle=\langle x_2\rangle=1/3\), the stripped **positive** BRST defect is \(+2/3\). A signed local representative subtracts \(2/3\) times the scalar current in units \(\hbar a^2/(4\pi)^2\), with other coordinates fixed.

An independent check of the mixed \(p q\) coefficient uses the pure-gauge bar-slash numerator identity. On the active dimensionally regulated fermion line the actual current derivative differs from the equivariant endpoint derivative by \(-\hat k^2\gamma_\nu/u^2\) in the \(S=\bar{\not k}/u\) convention. The scalar-vector and auxiliary responses have no such defect. The Yukawa bubble then gives \(+4\hat k^2\bar\ell_\nu/(u^2\ell^2)\). Its linear-\(q\) part has angular factor \(4(d-4)/(d+2)\) multiplying \(q_\nu\) on the unit radial pole, using the second moment \((d-4)/d\) and the mixed fourth moment \((d-4)/[d(d+2)]\). This is \(-4q_\nu/3\) in the finite DR jet in units \((4\pi)^{-2}\). Dividing by the tree vector \(-2q_\nu\) confirms \(+2/3\), including its sign.

## 2. Direct heat subtraction and all ordinary families

For either charged internal covariance \(P\), use \(P_h=hP\) with \(h(u)=e^{-\varepsilon u}\) at \(L=\infty\) and \(u=k^2\). In a pure gauge variation the unregulated split response is exactly the difference of endpoint transformations. The true heat split response multiplies that unregulated difference by **two** profiles on its original split edges. The equivariant reference instead transforms the two endpoints of the **profiled** covariance \(P_h\), leaving one active profile but differentiating it. This reference is only a Ward subtraction, not a change of vertices or of physical charge. In the product of ordinary vertices in a bubble, the sum of their endpoint transformations cancels the external matter variation. At a derivative scalar current the variation of the derivative on the gauge parameter is supplied by the seagull with one exterior vector; the same seagull appears in the actual and reference response, with the same original two profiles, and cancels in their difference. This follows by expanding the two covariant scalar currents with the same exterior \(V\) and the same free propagators at \(V=0\), before comparing the split active line. The true one-edge \(VV\) seagull tadpole is neutral and local in \(\bar\phi\phi\); it gives no ghost variation. The bosonic spectator is neutral, whether \(VV,VD,DV,DD\); the spectator of the fermionic pair is the neutral gaugino. In particular there is no additional active split at \(D\) or \(B'\).

The local defect is of degree two in \(p,q\), divisible by \(p\) from the endpoint subtraction. Reversing the two exterior scalar labels reverses the current and exchanges \(q\) with \(-p-q\): for the bosonic family this follows by reversing the scalar line and switching the two mixed orientations (both \(V,D\) change current sign before contracting them); for the spinor loop it is the reversed trace with opposite chirality and reversed active charge. The odd scalar-current tensor thus has the unique form \(p\cdot(p+2q)\). It suffices to compute the \(p\)-linear, \(q\)-linear coefficient of the large-loop-momentum jet. The ghost derivative contributes \(-ip_\nu\); its coefficient can be read as the constant exterior vector response with charged internal momentum shifted by \(k\mapsto k+a V\), acting on the active line only. This derivative is the first jet of the exact finite-momentum endpoint identity and is not an assertion that a zero-transfer amplitude suffices to define a counterterm.

Set \(G=1/u\), \(S_\lambda=k_\lambda/u\), \(\ell=k+q\), \(B(u)=h(u)/u\), and \(A(u)=h(u)^2-h(u)\); primes denote \(d/du\). Strip \(\hbar a^3\) and the exterior vector test component. In the unshifted scalar bubble the combined bosonic numerator is \(-(k-q)^2+\ell^2=4k\cdot q\); the \(VD,DV\) terms cancel as signed integrands with the same two profiles. In the Yukawa bubble the Majorana trace gives \(-4 k\cdot\ell\), in the same routing; these numerators are independently derived in the [scalar kinetic calculation](rigid-auxiliary-and-scalar-kinetic.md). The exact active first-jet differences at fixed \(k,q\) are
\[
 \begin{aligned}
 D^G_\nu&=A\,\partial_{k_\nu}G-(\partial_{k_\nu}h)G=-2 k_\nu M,\\
 D^S_{\lambda\nu}&=A\,\partial_{k_\nu}S_\lambda-(\partial_{k_\nu}h)S_\lambda
     =A\delta_{\lambda\nu}/u-2k_\lambda k_\nu M,\qquad
 M=A/u^2+h'/u .
 \end{aligned}
\]
The first term in each is the difference of actual \(h^2\partial P\) and the reference \(h\partial P\). The remaining derivative of \(h\) is not part of an ordinary heat vertex. Both Yukawa cyclic orders add to the same active charge response after reversing the momentum of the right-chiral order. The full mixed-jet vector response is therefore
\[
 B(\ell^2)\,[\,4k\cdot q\,D^G_\nu-4\ell_\lambda D^S_{\lambda\nu}\,]
 =
 B(\ell^2)\,[\,-4A(k+q)_\nu/u+8u k_\nu M\,].
\]
This computation keeps all spectator profiles and, unlike a replacement of a canceled denominator by a one-edge graph, retains the cutoff on every derivative path.

For rigor, evaluate the described Taylor projection on \(|k|>R>2(|p|+|q|)\). The unsplit ghost response is computed by the exact endpoint difference at nonzero \(p\). After Taylor to total external degree two, the high-momentum remainder is bounded by \(C(p,q)|k|^{-5}\); each derivative of a free propagator or \(h\) gains its power of \(|k|^{-1}\) there, since \(x^j e^{-x}\) is bounded. The remainder tends pointwise to zero upon removing the regulator by the unregulated endpoint identity. On the complementary compact region the exact difference also tends to zero by local integrability with separated propagator singularities. For \(L=\infty\) the radial tail calculation extends to \(u=0\) with an error tending to zero, because \(A=O(\varepsilon u)\), \(h'=O(\varepsilon)\) there. One can instead remove the lower proper-time cutoff at finite \(L\) then take \(L\to\infty\) **at fixed nonexceptional momenta**: on the tail \(e^{-Lu}\) and its derivatives tend to zero exponentially, and on the compact part use the exact difference, not its Taylor jet. No finite-\(L\) zero-momentum Taylor identity is claimed.

Expand \(B(\ell^2)=B(u)+2k\cdot q\,B'(u)+O(q^2)\). With \(\langle k_\mu k_\nu\rangle=u\delta_{\mu\nu}/4\), the coefficient of \(q_\nu\) in the actual-minus-reference vector response is
\[
 -4AB/u+(2A+4u h')B'
   =-6(h^3-h^2)/u^2+(2h^2-6h)h'/u+4(h')^2 .
\]
The radial measure is \(u\,du/(4\pi)^2\). Denote by \(C\) the coefficient of \(q_\nu\) in the stripped vector response after this measure. For \(h=e^{-\varepsilon u}\),
\[
 C=-6\int_0^\infty(h^3-h^2)\frac{du}{u}
       +[\,\tfrac23 h^3-3h^2\,]_0^\infty
       +4\int_0^\infty u(h')^2du
   =-6\log(2/3)+\frac{10}{3}.
\]
The last two terms are \(7/3\) and \(1\), respectively. Dividing by the unit tree vector jet \(-2q_\nu\) gives the **positive raw heat defect coefficient**
\[
  -3\log(3/2)-\frac53 .
\]
Thus the projected restoring scalar current has relative coefficient \(+3\log(3/2)+5/3\) in units \(\hbar a^2/(4\pi)^2\). In DR it is \(-2/3\) in those same units. These coefficients come from the direct Ward subtractions; no fit to an ordinary vertex comparison is used.

As an ordinary consistency check in heat, retain the seagull instead of subtracting the endpoint reference. The same two triangle families have actual summed first Taylor coefficient \(-6h^3/u^2+2h^2h'/u\). The seagull orientation sum differentiates \(-(k-q)^2\) through \(k-q\mapsto k-q+2a V\), with two profiles \(hB/u\), and yields \(+6h^2/u^2-2hh'/u\) after the angular Taylor expansion. Their integrated sum is \(-6\log(2/3)+1/3\), which differs from \(C\) by \(-3\), as expected from the independently computed \(+3/2\) kinetic coefficient times the \(-2q_\nu\) tree jet. Keeping the seagull in this check is essential.

This restores one local scalar gauge projection. It does not by itself restore the \(\xi V\bar\phi\Psi\) field-only row; that row compares this current, the fermion current, the derivative and connection pieces of the rigid antifields, and the gauge-Yukawa functions. The finite-scale BV cuts, exterior non-Abelian structure and full \(Q_1\) remain separate.

[Replay](replay-exterior-scalar-gauge-breaking.js) checks the mixed jet algebra and its angular average, the radial heat constants, and BMHV simplex moments.
