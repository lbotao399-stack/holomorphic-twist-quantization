# Covariant matter jets in the heat-kernel composite map

[Derive the two weights from the physical action](CUTS.md) · [Arbitrary-word evaluator](kernel.py) · [Matrix and integral tests](check.log) · [Map on the other sectors](../stage82/README.md)

## 1. The kernel

Work at zero superpotentials in the massless four-dimensional gauge theory. The gauge group is compact, with invariant inverse metric $\kappa^{AB}$ and arbitrary unitary matter representation. Use the standard to split heat path and minimal source subtraction of [Stage 82](../stage82/CUT.md). For the physical interpretation take a restored interaction. An independent finite renormalization of composite sources must be composed separately.

For the matter slots $X_i$ use $\bar\phi_I$ or the completed fermion $\Psi^I=\psi_+^I-i\sqrt2\,\bar F^{\ddagger I}$ of Paper III. The sign in the code is [converted on the dual](../stage81/DRESS.md). Their retained bottom values are $\gamma_I$ and $i\sqrt2\,\beta^I$. A commuting dotted spinor $z_i^{\dot a}$ encodes the symmetric covariant jets of the $i$th slot:
$$
 X_i(z_i)=\exp(z_i^{\dot a}\nabla_{+\dot a})X_i .
$$
Contract a word of these ordered slots by an arbitrary invariant tensor. Denote the resulting input by $\mathcal O$ and its tree image by $\mathcal O_H^{(0)}$. The latter uses the bottom values and $\partial_{+\dot a}$ in place of $\nabla_{+\dot a}$. Let $\rho_{i,A}$ act on slot $i$ before the invariant contraction. It is $-i t_A$ on the matter representation and the negative transpose on the dual. The action on a dual row is right multiplication by $+i t_A$.

In the output keep the terms with only bottom matter letters and plus derivatives. For $U_1$ the integrated gauge generator before its transport sign, the answer after tree projection is
$$
\boxed{\begin{aligned}
 \left.\pi_\infty U_1\mathcal O\right|_{\rm matter}
 &=\frac{g^2}{8\pi^2}
 \sum_{\substack{i\ne j\\\mathrm{ordered\ sites}}}
 \kappa^{AB}\rho_{i,A}\rho_{j,B}
 \int_0^1\frac{f_j(u)}{1-u}
 \left[
   \mathcal O_H^{(0)}\big|_{z_j\ \mapsto\ u z_j+(1-u)z_i}
      -\mathcal O_H^{(0)}\right]du,\\
 f_{\Psi}(u)&=u,\qquad
 f_{\bar\phi}(u)=
 \begin{cases}
 u,&0\le u<1/2,\\
 1,&1/2<u\le1 .
 \end{cases}
\end{aligned}}                                                        \tag{1}
$$
The value at the single midpoint does not affect the integral. The one-loop **forward** correction on this component is $-\pi_\infty U_1\mathcal O$. This is a change of composite representative. It is even. It is distinct from the odd Konishi variation of the scalar–fermion operator.

## 2. Why this is the entire specified component

Use $r=0$ for matter in the [field grading](../papers/III_twist_axiomatic/sections/s02_axioms.tex#L70-L87); there is no superpotential. Each heat transport preserves $\mathrm{tdeg}=\mathrm{gh}-R$ and the number of matter representation slots minus dual slots. The first statement follows also by adding the degree of the cut to that of the one-form line. The second follows on every free pair, each vertex and the external projection. These counts use the action tensors, without requiring a conserved axial current. In a matter-only bottom output, $\mathrm{tdeg}$ counts the $\Psi$ slots. Hence both numbers of letters are fixed.

Every extra power of $g$ in a covariant source adds one connection. A bulk cubic costs one power, a quartic two. On a one-loop insertion graph with $m$ initial sites and power $g^p$ the outgoing length is $m-2+p$. Each projected nonlinear tree preserves this rule by adding its own coupling order to the length. Only $p=2$ can occur. The active possibilities are two matter slots with two cubic vertices, a pair with one quartic, one matter slot and one active connection with one cubic, or two active connections on a tadpole. The quartic interaction with two internal matter ends has only vector outputs. The free marked tadpole has zero finite part. A single inactive $V_+$ vanishes under tree projection.

In more detail, at retained background with only matter values, the nonzero field rows in the Stage 23 substitution are
$$
 \bar\phi=\gamma,\qquad
 \psi_+=\tfrac13\Psi,\qquad \bar F^\ddagger=-\tfrac{i\sqrt2}{3}\Psi .
$$
Here $\Psi$ on the right means its retained value. The derivative of the interaction on these rows has only the possible remaining $\lambda_-$ slot from the two Yukawa and dual terms with $\bar\phi,\Psi$. This has no acyclic line. Thus the acyclic tree background equals the linear one. Moreover $A\bar\phi=A\Psi=A V_+=0$ as pairings. The independent one-loop bulk in [the split substitution](../stage82/PUSH.md#2-the-subtracted-ring) cannot shift the tree operator. The pure interaction and projected source sector has no complementary ring by [Stage 42 §§2–4](../stage42/split/README.md#2-which-edges-can-meet). Inactive or contracted $V_+$ gives zero there. The retained ring cancels the retained dressing. This leaves precisely the gauge generator of (1).

At a point the classical Dolbeault projection sets the other components and minus derivatives to zero. Its homotopy replaces a minus derivative by a positive form, and the classical retained interactions preserve total form degree. Hence every classical correction to this projection containing the homotopy vanishes. Any one-loop correction to the projection on the tree image has the free homotopy on the right, which kills that bottom word. This justifies reading this component after the full projected calculation.

**A sector with no other bottom output.** Suppose every independently phase-rotated flavour summand occurs in only one of the two matter types in the word. A pure word of either type suffices. Take the maximal dotted spin, equivalently polarize every derivative with a common dotted spinor, allowing separate scalar parameters on the sites. The separate matter counts force at least the original number of $\Psi$ and of $\gamma$. The bottom ghost and its derivatives have $\mathrm{tdeg}=1$ and $\mathfrak b$ has degree zero. The degree constraint therefore fixes all matter counts and excludes all ghosts. The only possible extra letter is $\mathfrak b$. Its weight is two, and a plus derivative has weight one in the same grading. Adding it removes two derivatives by weight. All remaining bottom letters have no dotted index before differentiation. Removing derivatives cannot produce the required maximal dotted spin. This proves that (1) gives the full bottom answer in this sector. With unrestricted flavour assignments or dotted traces the indicated projection matters.

## 3. From the two physical ends to (1)

The two [active-connection integrals](CUTS.md#3-the-vector-at-the-operator) replace a connection on a covariant jet at site $i$ and a matter field at site $j$ by a matter field of momentum $p_j$. The matter end of that pair receives $u p_j$, the connection $(1-u)p_j$. In the spinor contraction use $z_i\cdot\partial_+^{(j)}=z_i^{\dot a}\partial^{(j)}_{+\dot a}$ on the output field at $j$. Variation of the covariant exponential at $V=0$ is
$$
 g\int_0^1 e^{v z_i\cdot\partial_+}
 \rho_i(z_i^{\dot a}\delta V_{+\dot a})
 e^{(1-v)z_i\cdot\partial_+}X_i\,dv .
$$
The first exponential acts on the product to its right. The connection momentum enters the exponential with parameter $v z_i$. The same formula with $X_i$ varied gives the internal contraction at $j=i$. Thus before taking invariants the answer in the units of (1) is the sum over **all** $i,j$ of
$$
 \kappa^{AB}\rho_{i,A}\rho_{j,B}
 \int_0^1 f_j(u)\,du\int_0^1 dv\,
 z_i\cdot\partial_+^{(j)}
 \mathcal O_H^{(0)}\big|_{z_j\ \mapsto\ u z_j+(1-u)v z_i}.
$$
Integration in $v$ gives the difference of the endpoint values divided by $1-u$. The second endpoint has $z_j\mapsto u z_j$, independent of $i$. In the sum over $i$, contraction of the generator on all sites with the invariant tensor is zero, including the action on the already changed slot $j$. Therefore one may replace this second endpoint by the common unshifted word. The terms with $i=j$ now vanish. This proves (1), with the same-site contractions included. The map commutes with both total plus derivatives because a common translation of every $z_i$ commutes with the affine change of argument.

## 4. Explicit coefficients on any finite word

Use ordinary derivative powers, so the generating exponential carries the Taylor factorial. For a site $i$ of two-component derivative count $\alpha$ and site $j$ of count $\nu$, transfer $\lambda$ derivatives from $i$ to $j$, componentwise $0\le\lambda\le\alpha$. The output counts are $\alpha-\lambda,\nu+\lambda$. Write $n=|\nu|$, $r=|\lambda|$. The coefficient in (1), besides the ordered colour and coupling, is
$$
 \binom{\alpha}{\lambda}
 \begin{cases}
 -\displaystyle\sum_{\substack{0\le l<n\\\mathrm{geometric\ series}}} M_j(l),&r=0,\\[4pt]
 \displaystyle\sum_{\substack{0\le l<r\\\mathrm{binomial\ expansion}}}
       (-1)^l\binom{r-1}{l} M_j(n+l),&r>0 ,
 \end{cases}
$$
where the two integrals $M_j(n)=\int_0^1 u^n f_j(u)\,du$ are
$$
 M_\Psi(n)=\frac1{n+2},\qquad
 M_{\bar\phi}(n)=\frac{1-2^{-n-1}}{n+1}+\frac{2^{-n-2}}{n+2}.
$$
The multi-index binomial is the product of the two component binomials. For $r=0$ the integrand has $(u^n-1)/(1-u)$. For $r>0$ it has $u^n(1-u)^{r-1}$. This is [kernel.py](kernel.py).

On an irreducible matter sector take the invariant contraction of a scalar and a completed fermion. Put $C_{\mathcal R}\mathbf1=\kappa^{AB}t_A t_B$. Write $X_{10}$ and $X_{01}$ for one plus derivative on the first or second site of the tree output, respectively. In units $g^2 C_{\mathcal R}/(16\pi^2)$ the integrated generator acts by
$$
 X_{10}\longmapsto-\tfrac54 X_{10}+X_{01},\qquad
 X_{01}\longmapsto \tfrac54 X_{10}-X_{01}.
$$
On their sum it is zero. Modulo total plus derivatives at arbitrary common polarization and total order $m$, the momenta are opposite, giving the multiplier
$$
 2\int_0^1\frac{(f_{\bar\phi}(u)+f_\Psi(u))(u^m-1)}{1-u}\,du
 = 3-2 H_m-2 H_{m+1}-\frac{2^{-m}}{m+1}.
$$
Here $H_m$ is the harmonic number, $H_0=0$. At $m=0,1,2,3$ this gives $0,-9/4,-15/4,-467/96$. Without the active connection one would get zero at every order. The coefficient refers to the specified minimal heat prescription and the matter component. Changing the finite source terms changes the map.

Run `python3 -B research.py check 83`. The code leaves all group matrices uncontracted. [The source test](vertices.py) extracts the scalar coefficients from one nonzero component of the unique cubic matter tensor in the original action builder.
