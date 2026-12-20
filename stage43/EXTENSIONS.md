# Four-dimensional effective interactions

[Derivative evaluator](derivative.py) · [Tests](tests/check_derivative.py) · [Output](tests/derivative.log) · [Reduction for scalar potentials](../stage42/eft/REDUCTION.md)

Use the off-shell chiral and vector multiplets around the massless quadratic theory. Higher-derivative and mass vertices enter as formal interactions. Allow an invariant full-superspace integrand $K$, a chiral integrand $F$ and an antichiral polynomial $P(\bar\Phi,\bar{\mathcal W}_{\dot a})$ in the matter and field-strength superfields. The dotted field-strength indices are contracted to a Lorentz scalar. The multiplet denoted $F$ in a component formula is the auxiliary field. The gauge representation has zero symmetric cubic trace. All results refer to the single chiral Ward family and the matched source prescription.

## 1. Full-superspace and chiral vertices

With the order of Berezin integration in [Paper III](../papers/III_twist/appendix_conventions.tex#L43-L57) let
$$
 \Psi_{K,F}=\int d^4x
 \left[\int d\theta^+ d^2\bar\theta\,K+
             \int d\theta^+ F\right]_{\theta^-=0}.
$$
In the variation of an invariant integrand the compensating gauge transformation is zero. The translation in $Q_-=\partial/\partial\theta^--i\bar\theta^{\dot a}\partial_{-\dot a}$ integrates to zero. Moving the other odd derivative past $\partial/\partial\theta^+$ gives
$$
 Q_-\Psi_{K,F}=-\int d^4x
   \left(\int d^4\theta\,K+\int d^2\theta\,F\right)=-\delta S .
$$
This calculation permits covariant derivatives inside the integrands. The generator $-\Psi_{K,F}$ contains only fields, is invariant and has zero constant ghost shift. At $\xi^-=1$ the first bracket with the physical BV action adds $\delta S$ and the second vanishes. Apply the flow of [SHIFT §4](SHIFT.md) in the original variables with that generator. Its tree endpoint is exactly the deformed action. Descent restores the polynomial family. The new charge matrix in the transported basis is unchanged. The representatives need the same flow, including its finite source terms.

For example in a neutral one-field model with $K=\bar\Phi\Phi+\kappa(\bar\Phi\Phi)^2/4$, the mixed scalar derivative of $K$ is $1+\kappa\bar\phi\phi$. The term in the extra half-superspace primitive multiplying $\bar F$ is $-i\kappa\bar\phi\phi\,\bar F\psi_+/\sqrt2$, from the $\theta^+$ and $\bar\theta^2$ slots, in the same normalization as the free shear. Acting on $-\bar F^\ddagger-i\psi_+/\sqrt2$ gives the physical tree representative
$$
 -\frac{i}{\sqrt2}(1+\kappa\bar\phi\phi)\psi_+ .
$$
At zero superpotential the $\bar F$ equation reads
$(1+\kappa\bar\phi\phi)F=\kappa\bar\phi\psi_-\psi_+$ in this convention. Its substitution gives
$$
 Q_-\big((1+\kappa\bar\phi\phi)\psi_+\big)
 =-i\sqrt2\,\kappa\bar\phi\psi_-\psi_+
  +i\sqrt2(1+\kappa\bar\phi\phi)F=0 .
$$
Thus even a deformation with unchanged reduced differential can change a physical letter.

An antichiral projector $\nabla^2 K^\dagger/4$ is covered by the same step. Integrating the conjugate projector against its chiral measure and integrating the spinor derivatives by parts gives the full-superspace term. For the extension to scalar chiral densities written with arbitrary superspace derivatives, the additional input is the covariant chiral-cohomology decomposition in [Li, Liu and Chang, Appendix D](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/ec86fe6e1cfb36a16fee973d70d6692fa3ca9068/main.tex#L5237-L5277), with its stated off-shell hypotheses. The three classes of vertices named above do not require that classification.

## 2. Antichiral field strength

Use the projection setting the four translated pairs of [SHIFT §2](SHIFT.md) to zero. The field strength has bottom component $\bar\lambda_{\dot a}$. In the full triangular coordinates
$$
 V_{+\dot a}=\lambda_+=0,\qquad
 \bar\lambda_{\dot a}=-\tfrac12\partial_{+\dot a}\mathfrak c^{(0)},
 \qquad D=i f_{+-}=\tfrac i2\partial_{+\dot b}V_-{}^{\dot b}.
$$
The matter superfield at $\bar\theta=dx^-/4$ becomes $\gamma$. For the field strength, the $D$ part of the one-form combines with the mixed curvature, whose only terms are now derivatives of $V_-$. The derivative on the two-form sees $\lambda_-$ only. With $\varepsilon^{\dot+\dot-}=1$, $d^2x^-=dx^{-\dot+}\wedge dx^{-\dot-}$ and colour suppressed, the [component expansion](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/ec86fe6e1cfb36a16fee973d70d6692fa3ca9068/main.tex#L1445-L1481) gives
$$
\begin{aligned}
 \mathfrak c
 &=\mathfrak c^{(0)}+\tfrac12 dx^-_{\dot b}V_-{}^{\dot b}
                      -\tfrac i4d^2x^-\,\lambda_- ,\\
 \bar{\mathcal W}_{\dot a}\big|_{\mathcal T=0}
 &=-\tfrac12\partial_{+\dot a}\mathfrak c^{(0)}
   -\tfrac14 dx^-_{\dot b}\partial_{+\dot a} V_-{}^{\dot b}
   +\tfrac i8 d^2x^-\,\partial_{+\dot a}\lambda_-
 =-\tfrac12\partial_{+\dot a}\mathfrak c .
\end{aligned}
$$
The reference uses the opposite ghost convention. The minus sign in the last line follows from [Paper I's $s_0V_+$](../papers/I_dr_axiomatic/sections/s03_definitions.tex#L175-L180). Every scalar here contains an even number of the dotted strengths. Call their images $w_{\dot a}^A$ as in Paper III. They are odd jets and carry a dotted slot. The constant $w^A$ of SHIFT is even and has no dotted slot.

The integrated retained interaction is $\int\Omega\wedge[P(\gamma,w_{\dot a})]_{(0,2)}$, with the same potential sign as in [Stage 42](../stage42/eft/REDUCTION.md). To justify projection at **finite** coupling, transform the full antichiral vertex by the classical field change. It is a field-only functional, closed for the shifted differential, since its original variation is a divergence. The terms of positive pair count are closed separately because the shifted pair equations preserve count. Reverse the first arrows and divide by positive count, as in [OPERATORS §3](OPERATORS.md). The resulting primitive is field-only, local and invariant. Its bracket with every other field-only potential vanishes. The flow generated by this primitive adds all discarded terms in one tree step. Use the quantum flow before undoing the triangular change. No infinite sequence of tree-level potential corrections is implicit in projection.

## 3. All degrees in the kinetic function

An interaction $P(\gamma,w_{\dot a})$ has no emitting slots. Every attached holomorphic derivative contributes one momentum and one half unit of left weight. Therefore in [the cut count](../stage42/eft/REDUCTION.md) both the lower bound and the available momentum degree increase by the same number. No two such fluctuations contract. There is still one spoke per vertex, at most one potential and no bulk loop containing it. The gauge variation of $\partial_{+\dot a}\mathfrak c$ is the adjoint rotation, by differentiating the ghost bracket. Thus the classical bulk contact vanishes by invariance, including in the nonabelian case. The master anomaly is unchanged.

For a monomial of length $k$ with $d$ holomorphic derivatives in its density, an order-$n$ term using that vertex has $n$ ordinary gauge vertices, acts on $n+1$ inputs, gives $k-1$ outputs and adds $2n+d$ derivatives. The following changes to the [scalar algorithm](../stage42/eft/COEFFICIENTS.md) suffice.

1. Select a central $\beta^I$ or $\mathfrak b_A$. Take $-\delta P/\delta\gamma_I$ or $+\delta^L P/\delta\mathfrak c^A$ respectively. The left derivative crosses the preceding odd fields. A derivative on the consumed slot supplies $-q_{t_0}$ at the centre, where $q_{t_0}$ is the inward spoke current. This gives the Euler derivative at tree level.
2. Attach each arm to a distinct unconsumed central slot. Take a right derivative of the current ordered output, including all earlier tips in the interchange sign. Multiply by the row of $\mathsf M S_{X_1}\cdots\mathsf M S_{X_{\ell_i}}$ and append its tip. The arm ordering in Stage 42 counts each unordered collection once. A differentiated unused slot acts on its own output.
3. The current at an attached central slot is outward along the first rail. By [current conservation](../stage42/eft/PERIOD.md),
$$
 q_{u_{i1}}=p_i-\sum_{\substack{1\le j\le\ell_i\\\mathrm{spokes\ on\ arm}\ i}}q_{t_{ij}} .
$$
For every derivative add one derivative to the tip, then subtract each possibility of adding it to a spoke input instead. Iterate for higher powers. This is the expansion in [the evaluator](derivative.py). For a total derivative of the density the combined multiplier is $-q_{t_0}+p_0+\sum_{\substack{i\\\mathrm{arms}}}q_{u_{i1}}=0$ for each assignment. The tests detect a sign error even on a cut rail.

## 4. Exact physical coefficient at every order

Take two chiral multiplets of charges $1,-1$ under $U(1)$ and
$$
 P=\bar\tau\,\gamma_1\gamma_2\,w_{\dot a}w^{\dot a}
   =\frac{\bar\tau}{2}\gamma_1\gamma_2
     (\partial_{+\dot+}\mathfrak c)(\partial_{+\dot-}\mathfrak c).
$$
Here $\bar\tau$ has dimension $-2$. In $Q_n(\mathfrak b^{n+1})$ keep the monomial
$$
 (\partial_{+\dot-}\mathfrak c)
 (\partial_{+\dot+}^{\,n+1}\gamma_1)
 (\partial_{+\dot-}^{\,n}\gamma_2).
$$
The root consumes the first ghost derivative. No arm can begin on the other ghost since the gauge bracket is zero. Let $a,b$ be the lengths on the two scalars with $a+b=n$. A length-zero scalar stays free, with its $\beta_{i0}$ understood as one. To extract the desired momentum coefficient take $p_1=(X,0)$ and $p_2=(0,Y)$ in the ordered dotted components. The last ghost already uses its one momentum, so set that momentum to zero in every other factor. The reduced centre is $(\beta_{10}X,\beta_{20}Y)$. The central derivative and the two determinants give
$$
 -\alpha_0\beta_{10}X\,(-\beta_{20}XY)^a(\beta_{10}XY)^b .
$$
The arm coefficient $(-ig)^n(-1)^b$ cancels the determinant signs. With $\bar\tau(ig)^n/(2(32\pi^2)^n)$ removed, the signed moment before assignment is
$$
 -\frac{2}{(n+2)!}
 \frac{(b+1)!}{a!\,(n+1)!}\frac{a!}{b!\,n!}.
$$
The same expression holds for an empty arm by direct substitution. There are $(n+1)!$ assignments for each $(a,b)$. Thus
$$
 -\frac{2}{(n+2)!\,n!}
 \sum_{\substack{0\le b\le n\\\mathrm{second\ arm\ lengths}}}(b+1)
 =-\frac1{(n!)^2}.
$$
For the original physical input $\widetilde f_{++}^{\,n+1}$, replace the output by $\bar\lambda_{\dot-}$ and the two covariant scalar jets in the same order. The two basis factors are $(-4)^{n+1}$ and $-2$. The matched coefficient is
$$
 \boxed{\displaystyle
 \frac{(-4)^{n+1}\bar\tau(ig)^n}{(32\pi^2)^n(n!)^2}.}
$$
This is an operator matrix element. The complete sums after stripping the indicated factors in the $\mathfrak b$ basis give $-1,-1,-1/4,-1/36,-1/576,-1/14400$ for $n=0,\ldots,5$.

For the nonabelian test take the adjoint of $SU(2)$ and use its orthonormal invariant metric on the two scalar slots and the two field-strength slots. In the code the components are numbered $0,1,2$. The ordered input $(\partial_{+\dot+}\beta^0)\mathfrak b_0\mathfrak b_1\mathfrak b_2$ gives the coefficient of
$(\partial_{+\dot-}\mathfrak c^0)(\partial_{+\dot-}^3\mathfrak c^1)
(\partial_{+\dot+}^5\gamma_1)$, in the stripped normalization of the test, as
$$
 \frac1{6480}-\frac7{64800}+\frac1{2700}=\frac1{2400}.
$$
These are the one-, two- and three-arm parts, respectively. Both independent total derivatives of the density give zero in each part. The closed differential is checked through three loops on a second open word.
