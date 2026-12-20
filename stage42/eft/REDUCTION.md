# Arbitrary polynomial superpotential in the four-dimensional BMHV calculation

[Integral and all Taylor coefficients](PERIOD.md) · [Operator and nonzero families](COEFFICIENTS.md)

**Result.** Work locally in perturbation theory on flat space, at fixed nonzero chiral ghost selecting $Q_-$. Take a compact gauge group and a chiral representation $\mathcal R$ with vanishing symmetric cubic trace. For the vector and chiral kinetic terms of [Paper I](../../papers/I_dr_axiomatic/sections/s09_general.tex), take independent gauge-invariant $W(\phi),\bar W(\bar\phi)$ of arbitrary polynomial degree. Use formal couplings for the interactions, including mass terms. At fixed coupling order use [Paper I's local subtraction, sourced action principle and comparison of prescriptions](../../papers/I_dr_axiomatic/sections/s02_axioms.tex#L307-L371) with the local terms allowed by effective power counting. Then the direct holomorphic differential has a matched realization in BMHV. Its nonclassical terms on zero-form letters have precisely the fan and single-potential rules in [COEFFICIENTS](COEFFICIENTS.md). Arbitrary higher-dimensional terms in the untwisted action require their own reduction. The proof here covers the specified superpotentials. The comparison of the fixed-ghost result with the physical charge requires the rigid-ghost lift.

This extends the BMHV calculation of [the canonical branch, §§2–11](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/9ceefd7d0595bc2720bbb65622c0f4941ef9ccde/stage41/README.md#2-keep-the-original-free-gaussian). The holomorphic graph classification itself already occurs in [Li, Liu and Chang](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/ec86fe6e1cfb36a16fee973d70d6692fa3ca9068/main.tex#L1142-L1183). Here the hat integral, Jacobian, ordered moments and invariant-word coefficients are computed directly.

## 1. Classical charges and the regulator

The current matter variations in [s09:eq:var](../../papers/I_dr_axiomatic/sections/s09_general.tex#L38-L54) agree with [Paper III](../../papers/III_twist/supp_twist.tex#L32-L56). In particular $Q_-\phi^I=-i\sqrt2\psi_-{}^I$, $Q_-\psi_+{}^I=i\sqrt2 F^I$. For $\partial_I=\partial/\partial\phi^I$,
$$
\begin{aligned}
 Q_-\left(-\frac{i}{\sqrt2}\psi_+{}^I\partial_I W\right)
 &=F^I\partial_IW+\psi_+{}^I\psi_-{}^J\partial_I\partial_JW
 =-\mathcal L_W.
\end{aligned}
$$
The sign of the second term uses the odd first factor. The term with $\partial^3 W$ in $Q_-\mathcal L_W$ vanishes by the two equal minus slots. The antichiral interaction is the top component of $\bar W(\gamma)$ in the assembly of Paper III. Its expansion stops at the Hessian because there are two odd form variables, even for a sextic potential. The triangular field change involves the field variations, independent of $W$ with auxiliaries kept. The rest of the canonical splitting thus applies without a valence bound.

Explicitly, the classical antibracket pairs an antifield on the left with its field with positive sign. For the multiplicative lift $\sharp$ of [Paper I](../../papers/I_dr_axiomatic/sections/s03_definitions.tex), first undo gauge fixing. Complete the antifield shift by the triangular change of fields of [Paper III](../../papers/III_twist/supp_twist.tex). Denote their product by $T$, its free linear part by $T_{\rm lin}$ and put $\mathcal E=S_0-S_{\rm cl}^{\sharp}$ for the difference from the physical action lifted to $d=4-2\epsilon$. With $S_{\mathcal T}$ the contractible pairs,
$$
\begin{aligned}
 TS_0&=S_{\rm tw,red}^\sharp+S_{\mathcal T}^\sharp+T\mathcal E,\\
 \tfrac12\{TS_0,TS_0\}_d&=T\Delta_0,\qquad
 \{TS_0,T\mathcal O^\sharp\}_d-T(s_0\mathcal O)^\sharp
 =T\mathfrak E_\sharp(\mathcal O).
\end{aligned}
$$
The integrated topological density is zero for compactly supported perturbations. The full quadratic part $(TS_0)_2$ includes $(T\mathcal E)_2$. Both the free contraction and its graph are transported by $T_{\rm lin}$, so they are precisely the image of the original Lorenz–Feynman inverse. For the interaction one must transport the prescription from the retained vertices to the full interaction, as in §4.

The nonlinear retained density under the holomorphic volume form is
$$
 \tfrac g2 C^A{}_{BC}\mathfrak b_A\mathfrak c^B\mathfrak c^C
 +ig\mathfrak c^A(t_A)^J{}_I\gamma_J\beta^I+\bar W(\gamma).
$$
This is an insertion prescription on the same Gaussian. With $q$ the momentum at the first end, $k_{a\dot a}=i(\sigma^\mu)_{a\dot a}\bar q_\mu$, the zero-to-one and one-to-zero entries after removal of $\hbar/q^2$ are
$$
\begin{array}{c|cc}
 & (0,1) &(1,0)\\ \hline
 (\mathfrak c,\mathfrak b) & k_+{}^{\dot a}/4 & k_+{}^{\dot a}/4\\
 (\gamma,\beta) & k_+{}^{\dot a}/4 & -k_+{}^{\dot a}/4 .
\end{array}
$$
Here $a,\dot a$ are Weyl indices, $\mu$ is a barred four-dimensional component. For the first entry one needs both the ghost line and the mixed ghost–gaugino line. In the original quadratic inverse
$\langle\mathfrak c^A(q)\lambda_{\mathcal A}{}^B(-q)\rangle=i\hbar\kappa^{AB}\xi_{\mathcal A}/q^2$, where $\mathcal A$ is the full spinor slot. The two contributions are $1/8+1/8$. See the [block inverse and the four substitutions](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/9ceefd7d0595bc2720bbb65622c0f4941ef9ccde/stage40/README.md#10-invert-the-bmhv-quadratic-form). The earlier branch's mismatch of the matter variations has already been corrected on main. Use the signs above.

On these entries the free four-dimensional differential $Q$ acts by $-\theta^{\dot a}\partial_{-\dot a}/2$. For the Wick pairing operator $\partial_{P_d}$ and canonical BV contraction $\Delta_d$, $k_{-\dot a}k_+{}^{\dot a}=-\bar q^2$ gives
$$
 [\partial_{P_d},Q]=\frac{\bar q^2}{q^2}\Delta_d,\qquad
 [\partial_{P_d},Q]-\Delta_d=-\frac{\hat q^2}{q^2}\Delta_d .
$$
This identity is for retained legs. A full spinor line can contain $\hat{\not q}\bar{\not q}$ as well. A replacement of every ordinary matter cut by the scalar hat numerator would be incorrect.

## 2. Why opening gives exactly one spoke per vertex

Write $v$ for the number of vertices including an insertion, $e$ for lines, $n=e-v+1$ for loops. A vertex with a background field left over is still counted once. Keep all external fields and antifields. Use smooth compact source tests and nonexceptional external Euclidean data for ultraviolet coefficients.

After Feynman parametrization two fluctuating holomorphic momenta contract to zero since $\varepsilon_{++}=0$. Each ordinary line therefore contributes the stationary one-form $k_{f,+\dot a}dx_f^{-\dot a}$, as do the external Taylor derivatives through their momentum factors. The difference of the two vertex potentials is $t_fk_f$. Contracting every one-form with the raised potentials gives zero. On any connected subgraph the forms are in the $2(v-1)$-dimensional space of differences. Unless all currents there vanish, there is a nonzero annihilator. Thus a nonzero uncut term requires
$$
 e\le 2(v-1)-1,\qquad e\ge2n+1.
$$
Every loop subgraph is convergent after Gaussian contraction. In a sector scaling a set of its parameters down to zero, the determinant vanishes to order equal to the cycle rank by the positive tree expansion. The scale exponent is $e-2n-1\ge0$ for connected sets and the component bounds add for disconnected sets. Stationary currents are uniformly bounded by the sum of the absolute external injections componentwise, by cutting at an intermediate potential. These tests apply to nested parameter ratios. A self-line has zero form difference. This proves regularity for the retained graph sum, including arbitrary holomorphic jets, before the external $Q$ commutator.

The ordinary contact gives the classical variation at the source and the classical master equation elsewhere. The latter uses Jacobi, the representation identity and $\gamma_J(t_A)^J{}_I\partial^I\bar W=0$. After subtracting its dressings, one hatted cut raises the degree in forms by one. Hence $e+1\le2(v-1)$, or $e\ge2n+1$. For $m$ input derivatives the remaining holomorphic momenta have left weight $(e-1+m)/2$. The overall momentum degree after stripping the couplings is
$$
 e-1+m+4n+2-2e .
$$
Locality of the new Ward insertion requires degree at least $e-1+m$. Thus $e\le2n+1$. To apply locality, first subtract all lower insertions. Replacing a lower saturated cut by its polynomial replaces $e'-1$ momenta by exactly $e'-1$ derivatives, preserving both tests. At equality a proper lower insertion would leave an uncut graph with $e-e'=2(n-n')$, ruled out by the uncut bound if any outer line remains. This uses homogeneity in a massless subtraction with dimensionful vertices treated as tagged interactions. No ultraviolet argument takes the massless adiabatic limit.

It follows that $v=n+2$, $e=2n+1$. All external outputs of the rooted term have form degree zero. In a bulk graph orient each line from $\mathfrak b,\beta$ toward $\mathfrak c,\gamma$. Every vertex emits at most one line. Thus $e\le v$, and the only positive-loop bulk term is a triangle with three emitting vertices. Its symmetric colour traces are $\operatorname{tr}_{\rm ad}(\operatorname{ad}_X^3)=0$ and $\operatorname{tr}_{\mathcal R}(X^3)=0$. A potential vertex emits no line. This proves the bulk equation for the retained prescription.

In a rooted term two spokes joining the same vertices have proportional stationary currents. Their forms wedge to zero, also when one has been cut. Consequently the number of spokes is at most $n+1$. There are at least $n$ rails. Each rail uses one emitting interaction vertex. Two potential vertices would leave at most $n-1$ emitting vertices. With one potential there are exactly $n$ rails and $n+1$ spokes. Every emitting vertex sends its outgoing edge along a rail. In particular every spoke starts at a $\mathfrak b$ or $\beta$ input.

Each cubic vertex then has rail degree at most two. A component of the rail graph disjoint from the potential must contain a directed cycle. All vertices of such a component lie on that cycle by the degree bound. It has no outputs and all its grounded currents vanish. The remaining rail graph is connected, a tree, and its only possible branch vertex is the potential. This proves the claimed arms. Each tip leaves one output and the centre leaves $k-1$ minus the number of arms for degree $k$. Fewer than two outputs give zero at positive loop order. Indeed all currents then have at most one common dotted direction. The cut supplies at most one further independent form, giving rank at most $v<2(v-1)$. The same count without a potential gives at most $3(n+1)-2(2n+1)+h=h+1-n$ outputs for $h$ spokes. Hence $h=n+1$ and the rails form a path.

## 3. Coefficient from the physical inverse

Use the ordered $\mathsf M$ in [COEFFICIENTS §2](COEFFICIENTS.md). On a retained pair $(X,Y)$ the line and contact are respectively
$$
 \frac{(-1)^{|X|}}{4q^2}\mathsf M_{XY} k_{+\dot a}dx_f^{-\dot a},
 \qquad
 -\frac{(-1)^{|X|}}8\mathsf M_{XY}d^2x_f^- .
$$
Here $|X|$ is statistical parity. The integrated vertex volume contributes $-8$. At the central cut $(-8)(-1/8)=1$, giving the classical variation. At a newly attached vertex the spoke and inward rail give $(8/4)(1/4)=1/2$ after moving the previous open slot through the odd one-form. That sign cancels its propagator parity. Induct outwards in pairs of lines. The potential derivatives are even, and reordering two arms gives the input and output Koszul signs together. In the original contraction order shifting the odd cut through $c-1$ pairs gives $(-1)^{c-1}$. All label factorials cancel against vertex assignments. There is a reversal factor $1/2$ for the pure chain. With a distinguished potential the arms are unordered and have a fixed direction. This gives $2^{-n}$ times [the BMHV integral](PERIOD.md).

## 4. Returning the vertices to the original prescription

For arbitrary local sources use the renormalized Wick exponential $\mathcal Z$ on the same free graph and the renormalized master insertion $D_{\rm loc}$ of Paper I. Its sourced action principle gives
$$
 Q\mathcal Z(\mathcal V)=d\mathcal Z_{\mathcal V}\big(D_{\rm loc}(\mathcal V)\big),
 \qquad
 dD_{{\rm loc},\mathcal V}\big(D_{\rm loc}(\mathcal V)\big)=0 .
$$
The second identity follows by applying $Q$ again. The inverse tangent on the image exists since the connected expansion starts with the insertion and higher trees increase the interaction filtration. The second derivative term on two equal odd arguments vanishes. The zero-source linearization at a solution is $s_\hbar$. The quadratic master defect with both legs paired is included in this identity by Gaussian integration by parts, as in [the canonical calculation, §3](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/9ceefd7d0595bc2720bbb65622c0f4941ef9ccde/stage41/README.md#3-pull-back-the-ward-identity).

First compare the full interaction $TS_0-(TS_0)_2$ with the lifted retained interaction. Their difference $T\mathcal E-(T\mathcal E)_2$ is evanescent. The first discrepancy after inserting all lower local differences is supported on the total diagonal, by factorization on partial diagonals. Subtract its Taylor coefficients there. This gives $\mathcal Z'=\mathcal Z\circ Z$ and
$$
 dZ_\mathcal V D_{\rm loc}'(\mathcal V)=D_{\rm loc}(Z(\mathcal V)).
$$
One must include the finite terms generated by the evanescent changes. For example the squared-line insertion $\not q\hat{\not q}\not q=2\hat q^2\not q-q^2\hat{\not q}$ inside a pole counterterm has a nonzero finite contribution, as in [the matter-line calculation](../../stage40/evanescent/README.md).

Now run the **nonlinear** part of the canonical change backwards, from the identity to $T_{\rm lin}T^{-1}$, with instantaneous odd generator $\Psi_t$. Keep the Gaussian fixed. The renormalized action and insertion flow are
$$
 \dot{\mathcal V}=dD_{{\rm loc},\mathcal V}(\Psi_t),\qquad
 \dot{\mathcal O}=[J]\,dD_{{\rm loc},\mathcal V+\mathcal OJ}(\Psi_t).
$$
$J$ has the parity of the insertion and stands on the right. The first vector field is the graded commutator of the master field with translation by $\Psi_t$, so it commutes with the master field. At tree level it is the ordinary canonical flow. Its derivative on sources intertwines the differentials. Positive interaction order in each generator gives the inverse by reverse integration. Reapply the local comparison to the exact continuation $T_{\rm lin} S_0$ and undo the linear map. This constructs a finite **matched** prescription on the original fields. Fixed minimal subtraction also needs its actual finite source map and invariant bulk couplings.

The zero-form inclusion in the retained prescription is a chain map by §§2–3. Modulo interactions and loops, the complement consists of the algebraic pairs and the two-variable Koszul complex on $\partial_{-\dot+},\partial_{-\dot-}$. Its positive degrees contract by lowering the polynomial derivative count and wedging the corresponding one-form, divided by the sum of form and antiholomorphic derivative counts. The surviving holomorphic zero-form jets map identically. Repeating on the quotient in formal interaction and loop order proves the quasi-isomorphism. The statement refers to local insertions at a point, without quotient by total derivatives.
