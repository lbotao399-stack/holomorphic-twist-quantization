# From the cut to the covariant physical charge

[Source response](RESPONSE.md) · [The two markings](CUT.md) · [Covariant derivatives](COVARIANT.md)

## 1. A contraction whose kernel is closed under products

Use the invariant extension with the constant ghost shift $w^A$ of [Stage 43](../stage43/SHIFT.md#1-the-curvature-of-the-shifted-equation). This even variable is independent of the gaugino. Let $D_0,D_1$ be the constant and linear terms in the commuting supersymmetry ghost $\xi^-$ of the restored Ward variation. Superscripts $(n)$ indicate powers of $\hbar$. On simultaneous invariants
$$
 D_0^2=0,\qquad D_0D_1+D_1D_0=0,\qquad
 D_1^2=-D_0D_2-D_2D_0 .
$$
In the insertion calculation keep $i_w$ on the exterior side as well. Concretely one can add the linear Hamiltonian for the constant shift of $\mathfrak c$ to the action in [CUT](CUT.md). Its field Hessian is zero. The prescribed curvature $H_w$ there is a rotation Hamiltonian linear in integrated fields at fixed antifields. Its expectation equals its value at the mean, so its value and first variation cancel it in the tangent subtraction. The source action is then precisely the extended tangent of [the shift equation](../stage43/SHIFT.md). The input bound applies before setting $w=0$.

Put $d=D_0^{(0)}$. Use the [independent on-shell jets and Euler resolution](../stage43/DESCENT.md#1-point-jets-at-zero-supersymmetry-ghost) and undo gauge fixing for the choice of coordinates. Choose a list $z$ of covariant tensor jets lifting independent on-shell coordinates, before taking constant gauge invariants. Use symmetric covariant derivatives and straighten only the commutators, Bianchi and Euler relations. Thus $d z$ is the homogeneous bare-ghost rotation. In particular individual $z$ are generally not gauge cycles. The physical algebra is the invariant polynomials in $z$.

Use coordinates $y,v=d y$ for the remaining nonconstant pairs. They can be chosen as follows.

1. In the nonminimal sector start with the antighost and the dual of the multiplier.
2. Take the independent field antifield jets mapping to the Euler pivots and the ghost antifield jets mapping to the Noether combinations. Keep the full $d$ images, including their antifield terms.
3. Take every fully symmetric connection jet mapping to a positive ordinary ghost derivative. The pivot is $-1$ on the correspondingly normalized symmetric derivative.
4. Leave the undifferentiated ghost $\mathfrak c$ and $w$ as the last two variables.

This is a change of coordinates in the jet algebra. At the free point the Euler and Noether pivots, the derivative ghost pivots and the unconstrained jets are disjoint and exhaustive by [the resolution](../stage43/DESCENT.md#1-point-jets-at-zero-supersymmetry-ghost). Using the full images is a triangular perturbation in field number or in the formal couplings. The choices can be made equivariantly by applying each spacetime pivot to the entire corresponding internal representation. In particular $d v=R_w y$ where $R_w$ is the constant rotation. Inverting a formal higher-derivative deformation here means inversion at each coupling order about the undeformed free pivots.

Let $\pi$ kill $y,v,\mathfrak c,w$ and let $\iota$ include the invariant polynomials in $z$. Both are multiplicative. Use an odd derivation $h_0$ with $h_0 v=y$, $h_0 w=\mathfrak c$, zero on $y,z,\mathfrak c$. The operator $N=d h_0+h_0 d$ has
$$
 \begin{aligned}
 Nz&=0,& Ny&=y,& Nv&=v+R_{\mathfrak c} y,\\
 N\mathfrak c&=\mathfrak c,&
 Nw&=w+\tfrac g2[\mathfrak c,\mathfrak c].
 \end{aligned}
$$
In these formulas the bracket of adjoint elements uses $C^A{}_{BC}$. Indeed $d\mathfrak c=w+g[\mathfrak c,\mathfrak c]/2$ and $d w=0$. Thus $N$ is the count of the discarded variables plus terms increasing that count. It is invertible on $\ker\pi$ by the count expansion. It commutes with $h_0$ by $h_0^2=0$, and with $d$ on invariants by $d^2=0$ there. Put $h=h_0N^{-1}$ on $\ker\pi$, zero on $\iota$ of the physical algebra. Then
$$
 dh+hd=1-\iota\pi,\qquad
 h^2=h\iota=\pi h=0,\qquad
 \boxed{\ker h=\ker h_0.}
$$
Hence $\ker h$ is closed under products. Also $h$ is linear over included physical polynomials with the sign of an odd map. The projection and the contraction impose no freeness assumption on the *invariant* ring.

## 2. Physical insertion without a choice for each product

For a perturbation $\delta=D_0-d$, write
$$
 \iota_{\rm BRST}=(1+h\delta)^{-1}\iota,\qquad
 \pi_{\rm BRST}=\pi(1+\delta h)^{-1}.
$$
Use [the geometric-series proof](../stage43/OPERATORS.md#2-a-contraction-that-survives-the-quantum-correction). Every induced gauge differential has gauge ghost number one and is zero on the degree-zero target. In particular $\iota_{\rm BRST} A$ is the **unique** $D_0$-cycle with projection $A$ and $h$ equal to zero. Indeed any such cycle $a$ obeys $a=\iota A-h\delta a$.

Let $F$ be an arbitrary invariant physical polynomial of ghost number zero multiplied by an even total test, allowing independent polarizations. Define $u$ by the following three equations in increasing test and loop orders,
$$
 \begin{aligned}
 \pi u&=F,\qquad h u=0,\\
 0&=e^{-u/\hbar}\hbar D_0 e^{u/\hbar}1
   =d u+
   \sum_{\substack{n\ge1,\ 1\le r\le n+1\\\text{loop and input orders}}}
     \frac{\hbar^{n+1-r}}{r!}
     [\cdots[D_0^{(n)},u],\ldots,u]\,1 .
 \end{aligned}
$$
The term outside the sum is the tree gauge variation. To compute $u$, start with $\iota F$ and subtract $h$ of the displayed sum. At fixed loop power all terms with $r\ge2$ use smaller test degrees of $u$, and $r=1$ uses smaller loop powers. To see directly that this prescription solves the equation, at the first remaining bidegree the residual is $d$-closed by $D_0^2=0$ applied to the exponential. It projects to zero by ghost number. Subtracting $h$ of that residual therefore removes it.

Since $\ker h$ is closed under products,
$$
 \boxed{\displaystyle e^{u/\hbar}=\iota_{\rm BRST}(e^{F/\hbar}).}
$$
Indeed the exponential is a cycle, lies in $\ker h$ and projects to $e^{F/\hbar}$. Uniqueness holds for each test coefficient with a finite negative Laurent tail. This proves that the construction with arbitrary $F$ respects all polynomial identities among the invariants.

For the actual physical insertion in the original variables, use this lift and then the map $[\mathcal O]$ or the mean-field insertion of [RESPONSE §3](RESPONSE.md#3-the-inverse-on-local-operators). The map in the opposite direction, from the relative holomorphic words, is [the inclusion and gauge projection](../stage43/OPERATORS.md#3-which-composite-represents-a-holomorphic-word). A finite change of source acts on the inclusion as well as the charge.

## 3. Eliminate the gauge directions in the cut

On a variable insertion $a$ set
$$
 d_u a=e^{-u/\hbar}D_0(e^{u/\hbar}a),\qquad
 b=e^{-u/\hbar}\hbar D_1(e^{u/\hbar}).
$$
Then $d_u^2=0$ and $d_u b=0$. In $d_u a$ all terms with a spectator $a$ cancel by §2. For a commutator touching $a$ at loop $n$ there are at most $n$ factors $u$, so $d_u$ has no negative powers of $\hbar$. At zero test and loop degree it is $d$. The same input bound gives nonnegative powers in $b$. Consequently the following formula is recursive,
$$
 \boxed{\displaystyle
 e^{-F/\hbar}\hbar Q_\hbar(e^{F/\hbar})
     =\pi\left(1+(d_u-d)h\right)^{-1} b .}
$$
For the proof, write a $d_u$-cycle as its normalized lifted projection plus a $d_u$ boundary, using the contraction with perturbation $d_u-d$. Multiplication by $e^{u/\hbar}$ takes the boundary to a $D_0$ boundary and the normalized lift to $\ker h$ by §1. Its ordinary projection acquires the factor $e^{F/\hbar}$. Apply the uniqueness in §2 and the definition $Q_\hbar=\pi_{\rm BRST}D_1\iota_{\rm BRST}$. This proves the identity. It proves at once that $Q_n$ has order at most $n+1$ on the physical invariant algebra for this prescription.

For the entire maximal physical symbol use just the $\hbar^0$ part of these three steps. In the formula for $u$ take $r=n+1$ only. For $d_u$ take $n$ factors of $u$ and one differentiated argument. For $b$ take $n+1$ factors. Each coefficient is obtained from **the same forced classical background** in [CUT §3](CUT.md#3-the-whole-maximal-symbol-from-classical-response), with the constant and linear rigid-ghost terms selected separately. No physical gauge representative at loop order $n$ needs to be postulated. At the other input degrees use [the fluctuation count](RESPONSE.md#4-recursion-without-a-nonlocal-inverse) and the same equations above.

## 4. One-loop pair before imposing field equations

Write $q=D_1^{(0)}$, $a=D_0^{(1)}$, $b_1=D_1^{(1)}$. For a variation $L$ with $L1=0$ let $K_L(f,g)$ be its pair part $L(fg)-(Lf)g-(-1)^{|L||f|}f(Lg)$. For the next calculation polarize the two physical arguments $F,G$ to be even in total and put $f=\iota F,\ g=\iota G$. In these two equations $g$ is the second insertion. Expansion gives
$$
 \begin{aligned}
 Q_1&=\pi(b_1-a h q-q h a)\iota,\\
 K_{Q_1}(F,G)&=\pi\Big(
 K_{b_1}(f,g)- K_a(h q f,g)- K_a(f,h q g)-q h K_a(f,g)
 \Big).
 \end{aligned}
$$
For instance $h q(fg)=(h q f)g+f(h q g)$ and $h a(fg)=(h a f)g+f(h a g)+h K_a(f,g)$. Terms with an undifferentiated homotopy factor vanish under the multiplicative $\pi$. This derives all three gauge corrections to the pair. The last is from the lift of the composite. The first two involve the failure of the tree supersymmetry to preserve the chosen on-shell section on each argument. If the ordinary gauge identity has already been normalized so that $K_a$ vanishes on the indicated slots, only the rigid cut remains. In general compute the four terms with [the covariant susceptibility](COVARIANT.md).
