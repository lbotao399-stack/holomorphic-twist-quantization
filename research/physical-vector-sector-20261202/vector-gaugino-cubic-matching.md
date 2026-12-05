# The pure \(V\Lambda\Lambda\) and \(\Lambda^\ddagger c\Lambda\) vertices at one loop

Use the real adjoint \((T^b)^{ac}=-f_{abc}\), \([T^a,T^c]=-f_{ach}T^h\), \(\sum_aT^aT^a=-C_AI\), positive Euclidean Clifford, and the canonical covariant standard gauge \(\sigma=1\) shared with Costello. All exterior momenta are physical and generic before extracting a local Taylor jet; \(D\) and \(B'\) are retained. We compare the ordinary 1PI terms at \(L=\infty\) in the fixed classical coordinates and the same ordinary minimal schemes as the [gaugino kinetic calculation](scalar-source-input-matching.md). No finite independent restoring action is included in the graph differences.

Write \(d=4-2\eta,\ t=\hbar g^2 C_A/(4\pi)^2,\ H_n=\gamma_E+1+\log n,\ K=H_2\). Let \(w\) multiply the \(g C\gamma_\rho T^b V_\rho^b\) term of the skew action Hessian of the Majorana field, and let \(e\) multiply the classical gaugino gauge variation relative to its tree value. Thus \(w=e=1\) at tree level. Use \(\delta w=(w_{\rm HK}-w_{\rm DR})/t\) and similarly for \(e\) and the other local coefficients.

## 1. Complete primitive physical vertex \(V\Lambda\Lambda\)

There are two graphs at order \(g^3\). Each exterior gaugino needs an ordinary \(V\Lambda\Lambda\) vertex. These two vertices must be distinct in a primitive triangle. The third cubic, which carries the exterior vector, is either \(V\Lambda\Lambda\) on the fermion line or \(V^3\) on the vector line. The quartic pure vector interaction has no gaugino fields, and the alternative with just one cubic and one quartic would require both exterior gauginos at that single cubic, leaving a bridge. A pure ordinary ghost/multiplier/auxiliary vertex cannot accept one exterior gaugino and connect through an ordinary propagator to the other vertices; \(\Lambda^\ddagger c\Lambda\) leaves an unpaired gaugino antifield if used in a primitive here. These are pure-SYM graphs; a theory with chiral matter has additional matter-cycle contributions even for the displayed vector-multiplet exterior fields.

Fix the sign and the identical-Majorana normalization by first integrating the internal gaugino. With \(A_Q=g C \gamma_M T^a v^a_M\) the skew interaction for a quantum vector \(v\), the cross term in the action is \(\psi^T A_Q\Lambda\). Completing the odd Gaussian gives
\[
 -\tfrac12 \Lambda^T A_Q P_F A_Q\Lambda,\qquad
 P_F(k)=-i\not k C^{-1}/k^2 .
\]
The sign follows from \(+\tfrac12(A_Q\Lambda)^T P_F(A_Q\Lambda)\) and \(A_Q^T=-A_Q\). For the two external odd waves the two possible placements cancel the action's \(1/2\), equally in the loop and in the reference \(\frac12\Lambda^T A_{\rm ext}\Lambda\). There is no independent closed spinor-loop sign. At degree zero only a single physical spin matrix \(\bar\gamma_\rho\) remains after averaging. The color, spin and phase factors below are relative to \(+\frac12g\Lambda^T C\bar\gamma_\rho T^b\Lambda V_\rho^b\).

**External vector on the fermion path.** Use \(P_F\mapsto-P_F A_{\rm ext}P_F\) with \(A_{\rm ext}=g C B T^b V_\rho^b\) and \(B=\bar\gamma_\rho\). For example choose phases \(e^{ik(x-y)},e^{i(k-p)(y-z)},e^{i\ell(x-z)}\) on the two fermion and one vector covariances, with the exterior vector \(p\) at \(y\), first gaugino \(q\) at \(x\), second \(-q-p\) at \(z\), and \(\ell=-k-q\). In the zeroth UV jet the ordered spin polynomial apart from phases is \(\sum_M\gamma_M A B A\gamma^M\), \(A=\not k,\ u=k^2\). Its average divided by \(u\) is \((2-d)^2 B/d\), from the two Clifford sandwiches. The color uses
\[
 \sum_a T^a T^b T^a=-\frac{C_A}{2}T^b ,
\]
which follows by expanding \(\sum_a[T^a,[T^a,T^b]]=-C_A T^b\). The Schur sign is reversed by the inverse insertion and the two propagator phases give \((-i)^2=-1\). Hence the logarithmic angular coefficient in relative \(g^2 C_A\) units is
\[
 U_{\mathrm{fermion}}(d)=\frac{(d-2)^2}{2d}.
\]

**External vector on the vector path.** Use the same Schur term and replace its quantum vector covariance by the insertion of the ordinary \(-ig f_{acb}W_{MN\rho}\) Wick vertex. For the \(V^3\) at \(y\), take the fermion phase \(e^{ik(x-z)}\) and the vector phases \(e^{i\ell_1(x-y)},e^{i\ell_2(z-y)}\). If exterior momenta are \(q,p,-q-p\) at \(x,y,z\), then \(\ell_1=-k-q,\ \ell_2=k+q+p\), and the incoming momenta in its internal/outer slots are \(-\ell_1,-\ell_2,p\). At zeroth jet these are \((k,-k,0)\), so
\[
 W_{MN\rho}=2k_\rho\delta_{MN}-k_M\delta_{N\rho}-k_N\delta_{M\rho}.
\]
Contract it with \(\gamma_M A\gamma_N\). The first term averages to \(2(2-d)uB/d\), and the last two each give \(-uB\), by \(A^2=u\). The color is
\[
 \sum_{a,c} f_{acb}T^aT^c
 =\tfrac12\sum_{a,c}f_{acb}[T^a,T^c]
 =-\tfrac12 C_A T^b .
\]
The product of the \(-\) in the Schur term and the two phases \((-i)(-i)\) is positive. Thus \(U_{\mathrm{vector}}(d)=2-2/d\). The sign of its first Lorentz term relies on the incoming ordering \((k,-k,0)\) above, and is not imported from a different scalar-source routing.

These two angular coefficients sum to **\(d/2\) exactly**. Each graph originally has three edge profiles, and its numerator is quadratic at the zeroth jet. The finite-\(L\) heat jet is therefore \(2\mathcal L_3\), in relative \(t\) units, where \(\mathcal L_3=\log(L\mu^2)-\log8\). At \(L=\infty\), with nonexceptional data and a common IR mask on the zero-degree UV Taylor term, the scalar finite heat-minus-DR difference per unit residue is \(-H_3\). The expansion \(d/2=2-\eta\) supplies an additional \(-1\) to the DR finite part from the radial \(1/\eta\) pole. Thus
\[
 \boxed{\delta w=1-2H_3.}
\]
The pole \(2\) agrees with the sign and magnitude of the opposite minimal cubic-action counterterm. This calculation does not use a gauge Ward relation to set the finite vertex.

## 2. Ordinary gaugino BRST antifield vertex

Consider exterior \(\theta=\Lambda^\ddagger,\Lambda,c(p_c)\). In a primitive triangle the exterior \(\theta\) is at \(G=\Lambda^\ddagger c\Lambda\), whose two loop endpoints are \(c,\Lambda\). The exterior ordinary gaugino is at \(V\Lambda\Lambda\): a \(G\) there would leave a gaugino antifield with no ordinary pairing. The exterior ghost must be at \(U=V^\ddagger Vc\) or \(H=D^\ddagger Dc\); \(G\) and \(c^\ddagger cc\) have unpairable ordinary antifields if their ghost is exterior. The quartic alternative is excluded just as above since one cubic cannot supply the three exterior fields and survive in a primitive loop. Thus there is one Majorana line from \(G\) to \(V\Lambda\Lambda\), one ghost-to-antifield line to \(U\) or \(H\), and one bosonic line from \(U,H\) back to the ordinary gaugino vertex.

On the interior ghost endpoint the last \(U,H\) pair is physically the same terminal kernel as in the [vector BRST computation](vector-brst-cubic-common-gauge.md). Its relative sign from the unshifted gauge covariances is equivalently given by \(-igT^a[k^\beta V_\beta^a(k-p_c)+\sigma D^a(k-p_c)]\) after shifting only the interior antifield. The remaining bosonic end must be \(V_\alpha(\ell)\), \(\ell=p_c-k\). The contraction of the two terms is \([(1-\sigma^2)k_\alpha+\sigma^2(p_c)_\alpha]\mathcal D(\ell)\), with the same color, ordered odd factors, and cutoff profiles for both choices. Thus they cancel at the ordinary zeroth jet before integration for \(\sigma=1\), including in full dimensional continuation. At generic momenta their remainder has an explicit exterior momentum on an otherwise logarithmic graph; the regulator difference is zero in the limit. Therefore the raw ordinary \(\delta e=0\), not a value inferred from the physical vertex gauge identity.

## 3. Gauge–kinetic Ward projection

For the local comparison at the same fixed classical coordinates, use \(\delta Z=1-K\) for the kinetic gaugino coefficient from [the independent two-point graph](scalar-source-input-matching.md) and \(\delta a=K\) for the derivative part of the vector gauge variation from [the linear BRST projection](linear-brst-finite-restoration.md). The mixed \(D\) shear used later for a canonical normalization has not been applied to these coefficients. In the [pure physical derivative-of-ghost projector](mixed-gauge-rigid-curvature-projector.md), the condition is \(aw=eZ\). Expanding its two sides gives the raw residual
\[
 \delta a+\delta w-\delta e-\delta Z
 = 2(K-H_3)=-2\log(3/2).
\]
With the other three entries held fixed, adding \(+2\log(3/2)\) to the relative vector vertex difference cancels this local projection. It is a projected finite restoring condition, not a standalone non-gauge-invariant prescription for the full action. Separate \(VVV,V^4\), auxiliary, nonminimal, and mixed rigid-ghost conditions still have to be imposed in common coordinates.

The [exact replay](replay-vector-gaugino-vertex.js) checks both Clifford coefficients, the signed adjoint color identities, and the exact \(d/2\) sum.

[The chiral-matter increment](matter-vector-gaugino-cubic-matching.md) is computed separately, with the sterile and fixed-frame Majorana continuations distinguished.
