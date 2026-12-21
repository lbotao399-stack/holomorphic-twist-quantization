# A BMHV construction at every loop order for polynomial Wess–Zumino theories

[Gaussian change](WZ.md#1-which-line-breaks-the-identity) · [Locality with sources](../stage43/SOURCES.md) · [Physical projection](../stage43/OPERATORS.md)

Use finitely many off-shell chiral multiplets on flat space with the canonical quadratic reference, no gauge multiplet, and independent polynomials $W,\bar W$ of finite degree. Treat all couplings, including masses, as formal vertices. Use the perturbative local subtraction and separated-product hypotheses of [Stage 43 §1–2](../stage43/SOURCES.md#1-source-jets-and-ultraviolet-locality) at each finite source, jet, interaction and loop order. The result identifies the single chiral charge on physical point operators. It makes no assumption about a protected on-shell normal product in the original subtraction scheme.

## 1. A linear rigid action before passing to the equations of motion

In the paired continuation of [WZ §1](WZ.md#1-which-line-breaks-the-identity), use the full $d$-dimensional denominators and four-dimensional external field slots. Wick edges between physical vertices have no hatted spinor matrix. For the fermions this follows by inverting the kinetic matrix with sterile partners before any projection. Products of barred matrices leave identity wires in the extra spinor factor. The BMHV trace of the identity is four, so each closed extra wire contributes one. Contracting an open identity wire into another such wire is the identity. Consequently evaluating the extra spinor factor on these graphs commutes with every gluing of physical subgraphs. This argument would fail in the presence of a vertex with a hatted gamma matrix.

The matrix identity checked in [paired.py](paired.py) holds for **arbitrary** hatted momentum. Thus in the Wick functional of the physical variables $Q_-$ is a derivation of the paired Gaussian. Extend it to antifields by the cotangent action. Wick edges never use an antifield. On a source derivative, $Q_-$ acts by multiplying by a barred momentum or a constant matrix. Pole extraction commutes with both. Induction in the forest formula gives the same commutation on renormalized products. Keep open all evanescent momentum tensors, including derivatives on test functions, until the enclosing subtraction is done. This proves the linear Ward identity for the paired scheme without assuming that the auxiliary equation holds inside a composite.

Let $\mathcal Z$ be the full Wick exponential and $D_{\rm loc}$ its local master field as in [the separated-product construction](../stage43/SOURCES.md#2-local-master-field-from-separated-tests), with the action signs of the [engine](README.md). The free exterior differential is the sum of the linear rigid variation and the free Koszul–Tate differential, the latter sending each antifield to its Euler equation. Here the auxiliary dual is the Euler-coordinate dual, so $\bar F^{\ddagger I}$ goes to $F^I$. It is the negative of the [Stage 25 right antifield](../stage65/README.md#2-the-auxiliary-dual-and-the-change-of-frame), for which the arrow is $-F^I$. This accounts for the sign in the completion below. The defining identity is
$$
 (Q_-+\delta_{\rm KT,free})\mathcal Z(\mathcal V)
     =d\mathcal Z_{\mathcal V}\big(D_{\rm loc}(\mathcal V)\big).
$$
Here $d$ in front of a map is its derivative in the interaction. To see locality, split the tests into disjoint groups. The physical free equation on any joining line gives a delta distribution and hence zero on disjoint supports. The evanescent remainder vanishes between already regular groups. Polarize, subtract the contributions attached to proper subsets, and invert the tree leading insertion. The rest is supported on the full diagonal and is a finite jet by power counting. Applying the exterior differential twice gives $dD_{\rm loc}(D_{\rm loc})=0$ by injectivity of insertion and the graded symmetry of the second derivative.

The linear rigid part passes through $\mathcal Z$ unchanged. The remaining master field lowers total antifield number by exactly one, since the free equation does and every Wick contraction and subtraction preserves this number. In particular
$$
 D_{\rm loc}(\mathcal V)=Q_-\mathcal V
 \quad\text{on field-only interactions},\qquad
 dD_{{\rm loc},\mathcal V_t}=Q_-+\delta_{{\rm KT},t},
 \qquad
 \mathcal V_t=\mathcal V_{\bar W}+t\mathcal V_W .
$$
Both potential densities integrate to rigid cycles. The constant vertex case is taken locally by setting the derivatives of bulk coupling tests to zero. By antifield number $\delta_{{\rm KT},t}^2=0$ and $Q_-\delta_{{\rm KT},t}+\delta_{{\rm KT},t}Q_-=0$. The contact terms of $\delta_{{\rm KT},t}$ need not obey the ordinary product rule.

## 2. The initial value at $t=0$

In the convention $Q_-\psi_+^I=i\sqrt2 F^I$ include a word by the literal substitution
$$
 \bar\phi_I\longmapsto\bar\phi_I,\qquad
 \psi_+^I\longmapsto\psi_+^I-i\sqrt2\bar F^{\ddagger I}
$$
and ordinary plus derivatives. The second summand is the [auxiliary completion](../papers/III_twist/supp_twist.tex#L46-L47). With only $\bar W$ interactions the $\bar F$ equation on this word has just its tree contact. Indeed a line out of the $F$ slot reaches $\bar F\,\partial\bar W$. All the remaining fields at that vertex are $\bar\phi$. They have no line to a second source slot or to another antichiral vertex. Thus the hatted remainder on the distinguished line is on a tree and vanishes after physical restriction. Other components attached only to source spectators cancel in the inverse insertion. In particular a potential two-fermion bubble has the alternating product of the two plus momenta. Its centered plus-plus contractions vanish and the two means are parallel. These arguments apply to every selection of one auxiliary antifield, with the remaining antifields as spectators.

It follows that the inclusion intertwines the full initial operator differential with
$$
 Q_0\bar\phi_I=0,\qquad Q_0\psi_+^I=-i\sqrt2\,\partial^I\bar W,\qquad
 Q_0\partial_{+\dot\alpha}=\partial_{+\dot\alpha}Q_0
$$
extended as an odd derivation. There are no additional loop terms in this initial basis.

Here is the quasi-isomorphism check. In the free jets take independent leading derivatives in one noncharacteristic direction for each second-order scalar and first-order fermion equation, and the auxiliaries themselves. Together with the complementary jets these form linear coordinates. Each Euler jet pairs with its antifield jet. Reversing the arrow and dividing by their total positive occurrence count contracts the complement. The same resolution in formal couplings and $\hbar$ follows by iterating from the lowest remaining coefficient. Projection to the antifield-number-zero quotient thus computes the physical complex. Equivalently use the free contraction on the kernel of this projection, and add the rigid action by successive substitutions. Each extra contraction increases antifield number. In the free case the process terminates at fixed $\Delta+J_L$ for the single-charge complex, with positive weights for fields and antifields. In the interacting case apply the same contraction coefficientwise.

On free massless solutions, scalar jets of order $k$ are symmetric in $k$ undotted and $k$ dotted indices. Antisymmetry in a derivative pair reduces to the Laplacian. The Weyl equation removes the contraction with the spinor index, giving the bidegrees $(k+1,k)$ and $(k,k+1)$ for the two spinors. $Q_-\phi$ inserts one minus index into the undotted spinor. $Q_-\bar\psi_{\dot\alpha}$ inserts one minus derivative into the barred scalar. Multiplication by the minus index on symmetric tensors is injective. Its cokernel consists exactly of tensors with all undotted indices plus. The other letters contract by reversing these arrows. This proves the free statement for generators and, by the same occurrence-count homotopy, for words. Lifting on the quotient by the displayed inclusion in increasing $\bar W$ and loop order proves the initial statement.

## 3. Transport, including the contact on $F$

In the [source sign convention](../stage42/eft/REDUCTION.md#1-classical-charges-and-the-regulator), the field-only primitive for the engine's positive chiral vertices is
$$
 \Psi=\int d^4x\,\frac{-i}{\sqrt2}\psi_+^I\partial_I W,\qquad
 Q_-\Psi=\int d^4x\,
  \left(F^I\partial_I W+\psi_+^I\psi_-^J\partial_I\partial_J W\right)
  =\mathcal V_W .
$$
Therefore $dD_{{\rm loc},\mathcal V_t}(\Psi)=\dot{\mathcal V}_t$ **at every order**. The vector field $dD_{\rm loc}(\Psi)$ commutes with $D_{\rm loc}$ by differentiating $dD_{\rm loc}(D_{\rm loc})=0$ in the constant odd direction $\Psi$. The tangent of its flow is the required point-operator map.

Explicitly let $\iota_t$ act on a bottom word $X$ as in §2 at $t=0$. For a source variable $J$ with parity $|X|$, on the right, solve
$$
 \frac{d}{dt}\iota_t X=
 [J]\,dD_{{\rm loc},\mathcal V_t+(\iota_t X)J}(\Psi).
$$
Each entry is obtained from the full regularized Gaussian by the coefficient subtraction of [Stage 43 §4](../stage43/SOURCES.md#4-all-orders-and-the-remainder-at-finite-scale) with one extra primitive insertion. The rightmost position of $J$ includes the sign when $X$ is odd. The rigid piece has zero second derivative. Every iteration consumes one antifield. For an input with $r$ fermion letters this ordered iteration stops after at most $r$ applications, independently of loop order. This is a bound on the number of transport steps, not on the loop order inside one step. The inverse uses the path in reverse.

For example the first step on $\bar\phi_I(\alpha)(-i\sqrt2\bar F^{\ddagger J})(\beta)$ uses the residual $-\hat q^2/q^2$ after removing the ordinary contact from $-\langle F\bar F\rangle$. Two scalar lines meet $\Psi$. Its Hessian contributes $(-i/\sqrt2)\partial_I\partial_M\partial_K W\,\psi_+^K$. The prefactors from the odd source, completion and primitive give $(-1)(-i\sqrt2)(-i/\sqrt2)=1$. The hatted factor contributes $-(-2)/2=1$. The resulting triangle is precisely $T$ of [WZ §4](WZ.md#4-the-physical-operation). Taking the physical projection at the outset would erase this term.

Write $\pi_t$ for the quotient killing positive antifield number and the image of $\delta_{{\rm KT},t}$ at antifield number zero. Then
$$
 (Q_-+\delta_{{\rm KT},t})\iota_t=\iota_tQ_0,\qquad
 Q_-\,\pi_t\iota_t=\pi_t\iota_t Q_0 .
$$
The first identity is tangent transport, the second uses the anticommutator in §1. In the ordinary sterile prescription apply the finite comparison on **all** source coefficients first. Specifically, if $\mathcal Z_{\rm ord}=\mathcal Z_{\rm paired}\circ Z$, use $Z^{-1}(\mathcal V_t)$ and $(dZ)^{-1}\iota_t$. The diagonal recursion in §1 applied to the difference with all proper subsets matched constructs $Z$, starting at the identity. No auxiliary equation may be used to discard a forest with open hatted momenta. The comparison preserves antifield number and can be carried out before taking the rigid ghost coefficient. Projection there uses the transported Euler equations. This gives the physical map in ordinary BMHV with matched bulk couplings and finite sources. In this basis every $Q_n$ on the bottom word complex with $n>0$ vanishes. A prescribed untransported basis has its conjugated differential, with the nonzero one-loop examples of [WZ](WZ.md).

This proof uses only the physical sterile matter lines and the auxiliary change in §1. It does not extend the Gaussian commutation argument to hatted gluon couplings.
