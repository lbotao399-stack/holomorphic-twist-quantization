# Vary the covariant source itself

[Legendre calculation](CUT.md) · [Gauge projection](PHYSICAL.md) · [Local momentum formula](RESIDUE.md)

## 1. Pair cut in the unshifted physical theory

Take even total tests $F,G$ on the original field and antifield jets. Odd inputs are multiplied by independent odd tests before polarization. Use $S_0$ in $d=4-2\epsilon$, $s_0$ in four dimensions, and the lift $\sharp$ of [Paper I](../papers/I_dr_axiomatic/sections/s03_definitions.tex). The means are kept off shell. Write
$$
 \mathfrak E_\sharp(F)=\{S_0,F^\sharp\}_d-(s_0 F)^\sharp,\qquad
 \eta_F=G_d D_\Phi F^\sharp,\qquad
 G_d=(D_\Phi^2 S_0)^{-1}.
$$
Here $G_d$ is the ordinary gauge-fixed inverse in the given background with the $\hbar$ removed. The derivative $D_\Phi F^\sharp$ is a distribution supported at the insertion. Use all spinor, mixed, auxiliary, ghost and regulator blocks of the inverse. For two tests the bare connected response and its open counterterm are
$$
 C_d(F,G)=D_\Phi F^\sharp[\eta_G],\qquad
 B_2(F,G)=-\operatorname{Pole} C_d(F,G)+B_2^{\rm fin}(F,G).
$$
This is the distinct-test polarization of $[p^2]W_{d,0}$ before and after adding the term of $[p^2]B_{d,0}$ in [RESPONSE](RESPONSE.md). In the ordinary open prescription take the pole on elementary slots first and extend to nonlinear tests by the biderivation rule. Any additional finite pair must be taken in the same manner on the varied inputs. If a prescription closes indices before subtracting a product, convert by its finite comparison. Denote the physical limit of $C_d+B_2$ by $C$. It can depend on the background away from the insertion.

The quadratic line of [RESPONSE §4](RESPONSE.md#4-recursion-without-a-nonlocal-inverse) reads
$$
 \boxed{K_{s_1}(F,G)=s_0 C(F,G)-C(s_0 F,G)-C(F,s_0 G).}
$$
The first variation acts on all background dependence of the response, including the antifield dependence. For a nonlinear argument this equation follows first on elementary jets and then by the ordinary derivation property of $s_0$ and the biderivation property of both sides. Conversely polarize the stationary quadratic calculation of [CUT §3](CUT.md#3-the-whole-maximal-symbol-from-classical-response) with the two nonlinear tests. Before projecting to physical fields this gives
$$
 \boxed{\begin{aligned}
 K_{s_1}(F,G)=\operatorname{Ren}\lim_{\epsilon\to0}\Big[
 &D_\Phi\mathfrak E_\sharp(F)[\eta_G]
       +D_\Phi\mathfrak E_\sharp(G)[\eta_F]
       -D_\Phi^2\Delta_0[\eta_F,\eta_G]\\
 &+\{S_0,B_2(F,G)\}_d
       -B_2(s_0 F,G)-B_2(F,s_0 G)\Big].
 \end{aligned}}
$$
Indeed the other two terms in $D_\Phi\{S_0,F^\sharp\}_d[\eta_G]$ and its interchange are $C_d(s_0F,G)$ and $C_d(F,s_0G)$ and cancel the lower insertion. The single-point bracket of the two local tests vanishes by the [polynomial loop](CUT.md#2-move-the-cut-from-the-mean-to-the-fields). The two signs in the last line are fixed by subtracting the varied insertions. For a complex representation $\mathfrak E_\sharp$ and $\Delta_0$ must use the same continuation, including all hatted matter couplings. None of the formulas requires a real representation.

The first equation reads the cut as the failure of the renormalized connected propagator to commute with the classical symmetry. It does not make this failure locally exact. The primitive $C$ there is generally nonlocal. The second equation extracts the **local** failure directly. A change of $C$ by a finite local biderivation changes the cut by exactly the corresponding local commutator. The [gauge corrections](PHYSICAL.md#4-one-loop-pair-before-imposing-field-equations) are still required for $K_{Q_1}$.

## 2. Every derivative on an incoming letter

Use a commuting dotted polarization $z^{\dot a}$. For a representation field $X$ let
$$
 X(z)=\exp(z^{\dot a}\nabla_{+\dot a})X
$$
be its formal generating function of symmetric covariant jets. Write $\rho(V)$ for the connection action without $g$, namely $-iV^A t_A$ on a column, the negative dual on a row and $[V,-]$ on the adjoint in the real structure constants. Use the corresponding action on each tensor slot. Let $\delta$ be any even variation, or the total variation with an external odd test as in §1. Then
$$
 \boxed{\displaystyle
 \delta X(z)=e^{z\cdot\nabla_+}\delta X
  +g\int_0^1
     \rho\!\left(z^{\dot a}e^{t z\cdot\nabla_+}\delta V_{+\dot a}\right)
     X(z)\,dt .}
$$
Here $z\cdot\nabla_+=z^{\dot a}\nabla_{+\dot a}$ and the exponential in the second term acts in the adjoint. To prove the formula differentiate the exponential at each position. Before moving through the product the coefficient with $j$ derivatives at left and $k$ at right is
$$
 \frac1{j!k!}\int_0^1 t^j(1-t)^k\,dt=\frac1{(j+k+1)!}.
$$
Parallel transport respects the action on the two tensor slots by the Leibniz rule. Thus the second term is the variation of the line segment. Equivalently, with integer $m\ge1$,
$$
 \begin{aligned}
 \delta\big((z\cdot\nabla_+)^m X\big)
 &=(z\cdot\nabla_+)^m\delta X\\
 &\quad+g\sum_{\substack{0\le j<m\\\text{derivatives on the varied connection}}}
   \binom{m}{j+1}
   \rho\!\left((z\cdot\nabla_+)^j z^{\dot a}\delta V_{+\dot a}\right)
   (z\cdot\nabla_+)^{m-1-j}X .
 \end{aligned}
$$
This is a formula for each of $D_\Phi F^\sharp[\eta]$, the classical variation and the lifted variation. Since $\mathfrak E_\sharp$ is a derivation over the multiplicative lift and commutes with the lifted derivatives, the same formula gives its value with $\delta V$ replaced by $\mathfrak E_\sharp(V)$ and $\delta X$ by $\mathfrak E_\sharp(X)$. All other entries are lifted. **Even when $\mathfrak E_\sharp(V)=0$, the term with $\delta V=\eta_V$ remains in the response.** For the completed curvature use both
$$
 \delta f_{++}=\nabla_{+\dot a}\delta V_+{}^{\dot a},
 \qquad
 \delta\widetilde f_{++A}=\kappa_{AB}\delta f_{++}{}^B+
                        2i\,\delta\lambda^{\ddagger-}{}_A .
$$
In $D_\Phi$ the last term is zero in independent, flat antifield coordinates when that antifield is not shifted by gauge fixing. It must be retained in the full BV variation. The matter fermion uses its [auxiliary completion](../papers/I_dr_axiomatic/sections/s09_general.tex). On physical relative words a positive ghost jet is generated by
$$
 -2\int_0^1 z^{\dot a}e^{t z\cdot\nabla_+}\bar\lambda_{\dot a}\,dt .
$$
Differentiate this expression by the same rule.

For an explicit two-input correction let $Y$ be another covariant letter. In the following formula the free component index of the response is paired with $\rho$. The contribution from the line on the first input to $C_d(X(z),Y)$ is exactly
$$
 g\int_0^1
 \rho\!\left(z^{\dot a}e^{t z\cdot\nabla_+}
               (G_d D_\Phi Y^\sharp)_{V_{+\dot a}}\right)X^\sharp(z)\,dt .
$$
No derivative acts on $Y$ unless it comes from its own response. The same construction on both arguments produces the line–line term. In the first derivative coefficient the exact biderivation identity is
$$
 K_{s_1}(\nabla_{+\dot b}X,Y)=
 K_{s_1}(\partial_{+\dot b}X,Y)
 +g\rho(V_{+\dot b})K_{s_1}(X,Y)
 +g\rho(K_{s_1}(V_{+\dot b},Y))X
$$
for even total inputs. Thus a bare connection occurring as a spectator and an active connection have distinct coefficients. The last term vanishes only with an additional identity or a choice of representatives. These are the two different cancellations in [the ordinary curvature calculation](../stage73/README.md#4-the-product-check).

## 3. Higher symbols and words with any number of letters

A maximal input symbol is first order in each argument. This follows directly by taking $n+1$ commutators of an order-$n+1$ operator. Therefore, in [the classical response](CUT.md#3-the-whole-maximal-symbol-from-classical-response) solve with linear tests of **all elementary jets** first. For each physical covariant input $F$ substitute the covector $D_x F$ for the corresponding test in the resulting homogeneous symbol. Compute it by §2, now varying all independent jet coordinates. This includes the antifield part of each covector. The substitution is at the final background. A derivative in the calculation of the symbol never acts on its own test.

For an arbitrary physical word the lower orders in the number of touched inputs have a different rule. Polarize $r$ formal increments $v_1,\ldots,v_r$ of $x$. In applying the ordinary differential operator with coefficient $H_{n,r}(x,p)$ replace the $r$ test slots by the $r$-th derivative of the **whole word**, with the $1/r!$ already included in $H_{n,r}$. On a product, distribute the $r$ labelled increments over its factors in all ways. On one factor with a set of increments take the coefficient of their product in
$$
 \exp\left[z^{\dot a}\left(\nabla_{+\dot a}
             +g\,\rho(\delta V_{+\dot a})\right)\right]X(x+\delta x).
$$
Here the field slots of $X$ are evaluated on displaced jets and $\delta x$ is the linear combination of the increments with independent tests. In particular two variations of the curvature include both commutator terms from its quadratic part. The formula automatically retains repeated actions on the same line. Each ordered sequence of $k$ connection variations has the simplex measure $0<t_1<\cdots<t_k<1$ by iteration of §2. Sum over the assignments of the distinct variations to these positions, including their graded signs. For $Q_n$ use [PHYSICAL §3](PHYSICAL.md#3-eliminate-the-gauge-directions-in-the-cut) on the invariant input instead. Its exponential polarization needs no independent coordinates on the invariant quotient.

## 4. Which connection dependence is fixed?

Under a gauge rotation $U(x)$ a parallel transporter from $y$ to $x$ transforms by $U(x)$ at the left and $U(y)^{-1}$ at the right. Equivalently, varying the derivative by a commutator with the infinitesimal rotation in §2 gives its difference at the two ends by integration of a total $t$ derivative. The rotation of the field cancels the displaced end. The remaining base rotations cancel against the invariant tensor. This fixes every pure-gauge insertion. For example, in the ordinary endpoint this statement holds for the *restored* gauge cycle after its source transformation. Using it on an isolated hatted interaction would omit terms in the gauge identity.

For the independent transverse data take formal radial coordinates with origin at the insertion, only **after differentiating**. If $x^\mu V_\mu(x)=0$,
$$
 V_\mu(x)=\int_0^1 t\,x^\nu F_{\nu\mu}(t x)\,dt
 =\sum_{\substack{j\ge0\\\text{curvature jet orders}}}
    \frac{x^\nu (x^\rho\nabla_\rho)^j F_{\nu\mu}(0)}
         {j!(j+2)} .
$$
The equality follows by differentiating $t V_\mu(tx)$, using the radial constraint and the curvature definition. Along this ray the covariant transport is the identity. Applied to the covariant projected result, these ordinary jets give its coefficient in the independent physical basis. For the ordinary gauge-fixed kernel use the full response first. Radial coordinates for the final background do not set any component of the fluctuation propagator to zero.

Two changes of order of covariant derivatives differ by $g\rho(F_{\mu\nu})$. A change of the path with fixed endpoints also sees curvature. For the infinitesimal parallelogram this follows from
$$
 e^{u\cdot\nabla} e^{v\cdot\nabla}
 -e^{v\cdot\nabla} e^{u\cdot\nabla}
 =g\,u^\mu v^\nu\rho(F_{\mu\nu})+
 \text{terms of total displacement degree at least three}.
$$
Consequently a flat two-output coefficient and ordinary gauge covariance alone do not determine the answer on an arbitrary background. The missing data enter through the background inverse, the derivative of the insertion and the source comparison. For the matter pair [the direct cut](../stage58/README.md#2-the-straight-bilocal-and-the-first-curvature-term) resolves the three possible positions of the first curvature. The [moment formula](RESIDUE.md) applies when no such simplification of the internal line is available.
