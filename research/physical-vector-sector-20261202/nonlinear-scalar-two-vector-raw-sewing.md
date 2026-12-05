# Nonlinear scalar-source sewing: bulk and incoming terms at two exterior vectors

Use pure semisimple \(\mathcal N=1\) SYM, \(O=\Lambda^TC\Lambda/2\), the chosen chiral standard gauge and the exterior fields \(\xi V_\mu^b(p)V_\nu^c(s)\Lambda^e(q)\) in fixed classical coordinates. Strip
\[
 \mathcal N=\frac{i\hbar g^3}{(4\pi)^2}\,
 \operatorname{tr}_{\rm ad}(T^bT^cT^e)\,\bar\xi[B,E]\Lambda^e,\qquad
 B=\bar\gamma_\mu,\quad E=\bar\gamma_\nu.
\]
Use the real skew adjoint convention \((T^b)^{ae}=-f_{abe}\), with trace \(\mathcal C_{bce}=C_A f_{bce}/2\) on a simple factor and \(\operatorname{tr}(T^aT^b)=-C_A\delta^{ab}\). Start with generic off-shell exterior momenta and arbitrary source momentum \(-r=-p-s-q\). We take only the degree-zero local jet; no massless unregulated integral is evaluated at zero external momenta. Write \(\mathcal L_n\) for the minimally subtracted finite-\(L\) ordinary radial jet with \(n\) original profiles, and \(H_n=\gamma_E+1+\log n\) for the \(L=\infty\) difference constant (heat scalar jet minus the DR jet is \(-H_n\)). See the [ordinary outgoing calculation](nonlinear-scalar-two-vector-bilinear-descendant.md).

## 1. All source-free one-loop contact graphs in this row

The antifield slot that can be differentiated locally by \(O\) is \(\theta=\Lambda^\ddagger\). At cubic exterior field degree the 1PI one-loop action has three ordinary cubic vertices or one cubic and one quartic. The exterior \(\theta\) is at either the nonlinear rigid curvature vertex or the gaugino BRST vertex. A primitive cycle uses two internal endpoints per vertex. In the first case both internal endpoints at the rigid vertex are vectors. The remaining cubic vertices each have an exterior \(V\), so only two three-vector vertices, or the quartic vector vertex, can close the cycle. Matter vertices with exterior \(V\) cannot connect to the two vector endpoints of the rigid vertex. In the second case the two loop endpoints at the gaugino BRST vertex are \(c,\Lambda\). The rigid \(D^\ddagger\xi V\Lambda\) vertex must carry one exterior \(V\); the other exterior \(V\) can be on the gaugino line at \(V\Lambda\Lambda\) or on the ghost line at \(V^\ddagger Vc\). There is no corresponding quartic. In the pullback \(S_1^{(0)}\) an ordinary loop with rooted tree appendages is evaluated at the inverse tree coordinates; this strips those appendages. A tree appended to a one-loop vertex is not a fifth primitive. Singular subtractions here are the ordinary minimal ones, not a choice of the independent finite Ward-restoring action.

### Exterior antifield at the curvature vertex

The local bracket with \(O\) gives the cubic classical curvature tensor with the exterior gaugino a spectator. The loop integrands are therefore the two-vector cycle and quartic bubble of the [ordinary cubic output](nonlinear-scalar-two-vector-cubic-descendant.md#the-two-three-vector-vertices), with the **positive** action bracket sign. The two \(V^3\) vertices have angular coefficient \(1/2+1/d\); the quartic bubble has \(-3/2\). This comparison leaves the total momentum delivered to the loop \(p+s\), not \(p+s+q\), since \(q\) is spectator. Both internal indices on the curvature tensor are pinned to exterior physical axes by the antisymmetric Lorentz contraction of its jet; this part agrees for barred and full-dimensional curvature.

### Exterior antifield at the gaugino BRST vertex

Use the ordered ghost Gaussian before the exterior \(\theta\) bracket. With \(y\) at the gaugino BRST vertex and \(z\) at the rigid auxiliary vertex, the basic Schur term is \(+ig^2\theta_y\Lambda_y(\bar\xi B\Lambda_z)\) times the ghost propagator and \((T^h)^{af}(T^b)^{hj}\) in the two fermion colors \(f,j\). This is the [corrected action sign of B0](rigid-transverse-ward-b0-correction.md), not the sign of an adjacent marked cut.

1. **Gaugino-path insertion.** Place \(V_\nu^c(s)\) at a physical \(V\Lambda\Lambda\) vertex \(w\). Choose fermion phases \(e^{ik(y-w)}e^{i(k-s)(w-z)}\) and ghost phase \(e^{i(p+s-k)(y-z)}\), with exterior antifield momentum \(-p-s\). The signed skew-Hessian insertion is
   \[
     -P_F(k)(gCE T^c)P_F(k-s)
       = g\,\not k E(\not k-\not s) C^{-1}T^c
   \]
   times its two ordinary profiles. The color sum with exterior \(\theta\) fixed to \(e\) is
   \[
     \sum_{h,f,j}(T^h)^{ef}(T^c)^{fj}(T^b)^{hj}
       =\operatorname{tr}(T^bT^eT^c)=-\mathcal C_{bce}.
   \]
   In the local bracket with \(O\), transposition reverses the four gamma matrices without a net sign, as in the two-gamma B0 bracket. Thus the ordered spin numerator in \(i\hbar g^3 \mathcal C_{bce}\) units is \(-B(\not k-\not s)E\not k\), to be antisymmetrized under exterior exchange. In the zeroth jet \(\langle\not k E\not k\rangle/k^2=(2-d)E/d\), so the angular coefficient is \((d-2)/d\).

2. **Ghost-path insertion.** The ordinary \(V^\ddagger Vc\) insertion on the internal ghost line is equivalently the shifted interior vertex \(M_1=g(\partial_\nu c')T^c V_\nu^c c\) inside \(M^{-1}=M_0^{-1}-M_0^{-1}M_1M_0^{-1}+\dots\). This substitution involves only the interior gauge-fixing covariance. It does not shift the exterior coordinate \(\theta\) or eliminate \(D\). Choose \(\ell=p+s-k\) on the segment from \(w\) to \(y\), and \(\ell-s\) from \(z\) to \(w\). The \(c'\) at \(w\) has incoming momentum \(-\ell\), so the extra vertex in the inverse is \(+ig\ell_\nu T^c\). With the Schur \(+i\) and fermion covariance \(-i\not k C^{-1}\), the phase is \(+i\). The color contraction is
   \[
      \sum_{h,j,f}(T^h)^{ef}(T^c)^{hj}(T^b)^{jf}
        =\operatorname{tr}(T^eT^cT^b)=-\mathcal C_{bce}.
   \]
   After the local bracket the ordered spin factor is \(-B\not k\,\ell_\nu\). At zeroth jet \(\ell=-k\), yielding \(+1/d\) after exchange. All three ordinary profiles are present even though the internal scalar ghost–auxiliary end has no momentum numerator.

The bulk sum is therefore
\[
 U_{\rm bulk,3}(d)=\left(\tfrac12+\tfrac1d\right)+\tfrac{d-2}{d}+\tfrac1d=\tfrac32,\qquad
 U_{\rm bulk,2}(d)=-\tfrac32 .
\]
The residues cancel, including the \(O(d-4)\) pieces of the **three-edge subtotal** before its radial pole. Thus the finite-\(L\) ordinary action bracket is \(\tfrac32(\mathcal L_3-\mathcal L_2)\); the finite ordinary heat-minus-BMHV action bracket is \(-3H_3/2+3H_2/2\).

## 2. Incoming operator terms under the nonlinear classical variation

At one loop, with rigid degree zero, the [ordinary \(O\to\Lambda\Lambda\) graph](scalar-source-input-matching.md) gives \(4C_A\mathcal L_3\) in units \(\hbar g^2/(4\pi)^2\). For the target coefficient its nonlinear curvature variation has bracket
\[
 2g (T^b)^{ec}\bar\xi(-i[B,E]/4)\Lambda^e
     =\tfrac12 i g f_{bce}\bar\xi[B,E]\Lambda^e.
\]
Thus this input piece contributes \(4\mathcal L_3\) in \(\mathcal N\) units.

The [lower-degree one-ghost incoming antifield graph](scalar-source-finite-scale-ordinary.md#2-a-separate-incoming-antifield-entry) has coefficient \(+i\hbar g^2\operatorname{tr}(T^bT^a)\mathcal L_3\theta^{aT}B\xi V_\mu^b/(4\pi)^2\). Its nonlinear gaugino antifield variation is \(s_{0,\xi^0}\theta^a=+g C E (T^c)^{ae}\Lambda^e V_\nu^c\) for this selected term, continuing the sign of \(+iC\not q\Lambda\) from the free equation of motion. Since \((CE\Lambda)^TB\xi=-\bar\xi BE\Lambda\), its contribution after Bose exchange is \(-2\mathcal L_3\) in \(\mathcal N\) units. The sum of these two incoming pieces is \(2\mathcal L_3\).

To see why no analogous degree-three source coefficient is omitted, classify the possible classical variations by the field being varied. The linear rigid variations \(s_\xi V\propto\Lambda\), \(s_\xi\Lambda\propto\partial V,D\), \(s_\xi D\propto\partial\Lambda\) can reach the physical zero-derivative jet from the degree-three physical input only through a \(V^3\) entry for \(s_\xi V\); all other options either carry a derivative or have a surviving auxiliary. In a primitive pure \(O\to V^3\) graph both endpoints leaving \(O\) must be gauginos; each of the three ordinary vertices therefore has exterior vector and continues two gaugino slots, or it cannot connect to \(O\). The closed chain has four propagator slashes and three ordinary gamma matrices, whose odd trace vanishes before momentum integration. Pure \(O\to VD\) at degree two (which would otherwise vary by \(s_\xi D\propto V\Lambda\)) is absent by the same incidence constraint: the only \(D\)-interaction in pure standard gauge is a ghost–antifield interaction and it leaves no gaugino slots if its \(D\) is exterior. For a one-\(\xi\) source with antifields, to yield the pure jet one must remove the sole negatively graded slot. Free \(s_{0,\xi^0}\theta\) has a derivative and free \(s_{0,\xi^0}V^\ddagger\) has derivatives or the retained multiplier; \(s_{0,\xi^0}D^\ddagger\) gives \(D\) or the multiplier, while \(s_0c'\) gives the multiplier. The remaining free variations of negatively graded slots have antifields, gauge ghosts or derivatives/auxiliary fields in this slice. At nonlinear order the \(V^\ddagger\) equation has \(V\partial V,\Lambda\Lambda\) at field degree two and cannot replace the antifield in a degree-two source to give \(\xi V^2\Lambda\) with zero derivatives. The pure action has no nonlinear physical \(D\) equation. The gaugino antifield equation is therefore the relevant incoming nonlinear term. The tree pullback and \(Y_{S_1[L]}\) subtraction remove the tree appendages associated with the scale map and the loop on a separate branch, respectively. The lower-degree source color tadpole vanishes. These arguments are for the stated local jet and leave other antifield/source rows open.

At \(L=\infty\), the physical input graph contributes \(2-4H_3\) after subtracting BMHV (the \(-2\) in the DR graph comes from its \(d=4-2\eta\) spin factor), and the antifield input contributes \(+2H_3\) because its angular numerator has no \(d-4\) part. Their sum is \(2-2H_3\), before finite independent source-pair restoration.

## 3. Raw sewing checks

Combine the independently calculated ordinary coefficients at finite \(L\):
\[
 \tfrac32(\mathcal L_3-\mathcal L_2)
 +2\mathcal L_3
 -\left(\tfrac{13}2\mathcal L_3-3\mathcal L_4-\tfrac32\mathcal L_2\right)
 =-3(\mathcal L_3-\mathcal L_4).
\]
There is no \(\log L\) term. The finite correction is exactly \( -3\log(128/81)\), the negative of the difference between the two [independently completed cut sums](nonlinear-scalar-two-vector-auxiliary-cuts.md). Thus the raw minimally subtracted ordinary-and-cut expression gives \(3\log(3/4)\), matching direct-UV Costello in this projected coefficient. Both exterior polarizations and color commutators were retained. This is an equality of local zeroth jets, not equality of the two finite-momentum functions.

For the ordinary regulator comparison use the [barred BMHV outgoing map](nonlinear-scalar-two-vector-barred-bmhv.md) with its minus commutator sign. The bulk, incoming, and minus outgoing terms give
\[
 \left(-\tfrac32 H_3+\tfrac32 H_2\right)
 +(2-2H_3)
 -\left(3H_4-\tfrac{13}2 H_3+\tfrac32H_2-\tfrac32\right)
 =\tfrac72+3\log(3/4).
\]
**Cross-check target, subsequently verified by the [direct BMHV calculation](nonlinear-scalar-two-vector-bulk-fierz.md):** in identical tree coordinates and the same raw convention, the independently calculated direct marked BMHV insertion plus the graph with the bulk evanescent insertion on the marked cycle should then give \(-7/2\). The ordinary calculation does not compute that insertion and does not fix any finite nonlinear action or source-pair restoration. No full \(s_1\) or \(Q_1\) is inferred.

Run [the exact bulk and incoming replay](replay-nonlinear-scalar-raw-sewing.js) for the color, Clifford, and sewing coefficients.
