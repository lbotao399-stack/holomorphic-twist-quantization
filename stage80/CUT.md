# What the BMHV cut measures

[Opening the insertion](RESPONSE.md) · [Covariant source](COVARIANT.md) · [Checks](README.md)

## 1. The two Legendre transforms

Use [the single-point logarithms](RESPONSE.md#1-one-local-source) $B_d$ and $W_d$. In the next equations all objects are regulated. Write $X=(\Phi,\Phi^\ddagger)$ for the original background, $Y=(\Phi+\eta,\Phi^\ddagger)$ for the mean shifted by $B_d$ at the **same** ordinary linear source $J$. Write $\Gamma_{B,d}$ for the Legendre transform with action $S_{\rm tot}-B_d$. The pairing $J[\eta]$ is the integrated dual evaluation in field variables. The defining equations are
$$
 \begin{aligned}
 D_\Phi\Gamma_{B,d}(Y)&=J=D_\Phi\Gamma_d(X),\\
 W_d&=\Gamma_d(X)-\Gamma_{B,d}(Y)+J[\eta].
 \end{aligned}
$$
All inversions are expansions at the gauge-fixed free propagator. If $\Gamma_d$ is defined by $J[\Phi]-\hbar\log Z(J)$, subtraction of the two transforms gives exactly the logarithm of the normalized expectation of $e^{B_d/\hbar}$.

For an even functional $A$ denote its master defect $\{A,A\}_d/2$ by $\Delta(A)$ in this calculation. The BV Laplacian is $\Delta_d$ in [Paper I](../papers/I_dr_axiomatic/sections/s02_axioms.tex#L72-L83) and is a different operation. The field part of $D A[\{A,-\}_d]$ is $\Delta(A)$ and its antifield part is also $\Delta(A)$, by the two terms of the antibracket and graded antisymmetry. By the constant bracket in these coordinates, for an independent field increment $v$,
$$
 \{\Gamma_d,D_\Phi\Gamma_d[v]\}_d
     =D_\Phi\Delta(\Gamma_d)[v].
$$
The equality of the ordinary sources makes the antifield variation of $\Gamma_d$ at $X$ identical to that of $\Gamma_{B,d}$ at $Y$. The terms containing the variation of $\eta$ cancel by stationarity. The common $J$ cancels the two remaining field terms. Consequently
$$
 \boxed{\displaystyle
 \{\Gamma_d,W_d\}_d
  =\Delta(\Gamma_d)(X)
    +D_\Phi\Delta(\Gamma_d)(X)[\eta]
    -\Delta(\Gamma_{B,d})(Y).}
$$
This identity is at fixed external antifield coordinates for the Legendre transform. Varying the antifields in the **antibracket** is necessary. Even if a component will be evaluated at zero antifields, setting them to zero before taking this bracket loses one of the two terms in the proof.

## 2. Move the cut from the mean to the fields

For a local regulated action $A$, translation of the integration variable by $\{A,\Phi\}_d$ gives
$$
 \left\langle\Delta(A)-\hbar\Delta_d A\right\rangle_{A,J}
     = J\big[\langle\{A,\Phi\}_d\rangle_{A,J}\big]
     = \Delta(\Gamma_{A,d}).
$$
The last step differentiates the Legendre transform in the antifield direction. The change of variable includes the supertrace of the field derivative. In BMHV $\Delta_d A=0$ by the scaleless polynomial momentum integral. The same single-point rule gives $\{B_d,B_d\}_d=0$. Before evaluating any other integrals, this bracket joins two local factors already fixed at the same point by a differentiated delta. Its extra unconstrained momentum appears only polynomially. The statement does not discard deltas between distinct sources prior to their integration.

Write $\langle\cdot\rangle_{B,J}$ for the shifted expectation and use $\Delta(S_{\rm tot})$ with **all** bulk counterterms. Substitution gives
$$
 \begin{aligned}
 \{\Gamma_d,W_d\}_d
 &=\langle\{S_{\rm tot},B_d\}_d\rangle_{B,J}\\
 &\quad-\Big(
 \langle\Delta(S_{\rm tot})\rangle_{B,J}
 -\langle\Delta(S_{\rm tot})\rangle_J
 -D_\Phi\langle\Delta(S_{\rm tot})\rangle_J[\eta]\Big).
 \end{aligned}
$$
The derivative in the last term holds $\Phi^\ddagger$ fixed and differentiates the ordinary source $J=D_\Phi\Gamma_d$. The first expectation varies the insertion at its own end. The parenthesis measures the bulk Ward breaking seen by the insertion after removing the vacuum contribution and its propagation through a single shift of the mean. The linear subtraction enforces the one-particle-irreducible condition. All three terms in the parenthesis must be formed before the regulator is removed. The restored identity on elementary fields does not permit setting them to zero inside the limit.

Equivalently, the first variation of the shifted mean at $B_d=0$ is the connected elementary two-point inverse times the inserted linear source. Differentiating $\langle\Delta(S_{\rm tot})\rangle_J$ with respect to the mean amputates that ordinary external line. Its contraction against $\eta$ removes precisely the single-line connection to the insertion. This is the origin and sign of the subtraction.

Take the physical limit on the **combined** expression with the full open subtractions. It is $\{\Gamma,W\}$ because $\Gamma_d,W_d$ and their exterior derivatives are regular there. Equation [RESPONSE §4](RESPONSE.md#4-recursion-without-a-nonlocal-inverse) then removes the variations of previously defined sources. A cut in this identity is a term in the local Ward identity. No propagator is put on a positive-energy mass shell.

## 3. The whole maximal symbol from classical response

In coefficient $\hbar^0$ of $W_d$ keep $S_0$ and the coefficient $B_{d,0}$ of $\hbar^0$ in $B_d$, including its nonlinear point counterterms. Now $\eta$ denotes the corresponding tree shift. The only field equation is
$$
 \boxed{\displaystyle
 D_\Phi S_0(X+\eta)-D_\Phi S_0(X)
   = D_\Phi B_{d,0}(p,X+\eta).}
$$
The antifields of $X+\eta$ are those of $X$. This is a forced equation about an **arbitrary off-shell background**. The source on the right is supported at the insertion. It can carry arbitrary derivatives and an arbitrary invariant gauge tensor. With $G_d=(D_\Phi^2 S_0(X))^{-1}$ the gauge-fixed background inverse, the first two homogeneous shifts are
$$
 \begin{aligned}
 \eta_1&=G_d\,D_\Phi P^\sharp,\\
 \eta_2&=G_d\left(D_\Phi [p^2]B_{d,0}
        +D_\Phi^2 P^\sharp[\eta_1,-]
        -\tfrac12 D_\Phi^3 S_0[\eta_1,\eta_1,-]\right).
 \end{aligned}
$$
The Hessian of an elementary linear $P^\sharp$ is zero. The second formula also applies to a prescribed nonlinear forcing. For every $j$ substitute only $\eta_{<j}$ on the right after moving $D_\Phi^2 S_0\,\eta$ to the left and take degree $j$. No two-point function beyond the original inverse in the background is needed at this order. Each use of this equation joins response branches by an ordinary derivative of the physical action. Symmetry factors are the Taylor factorials.

Set $\Delta_0=\{S_0,S_0\}_d/2$ as in [Paper I](../papers/I_dr_axiomatic/sections/s03_definitions.tex#L12-L28). Equations §1–2 reduce to
$$
 \boxed{\begin{aligned}
 [\hbar^0]\{\Gamma_d,W_d\}_d
  &=\{S_0,B_{d,0}\}_d(X+\eta)\\
  &\quad-\int_0^1(1-t)\,D_\Phi^2\Delta_0(X+t\eta)[\eta,\eta]\,dt,\\
 D_p W_{d,0}&=D_p B_{d,0}(p,X+\eta).
 \end{aligned}}
$$
The integral is exactly $\Delta_0(X+\eta)-\Delta_0(X)-D_\Phi\Delta_0(X)[\eta]$ by Taylor's formula. The second equation follows by differentiating the stationary value. It is the mean to be used in the lower-insertion subtraction. It includes the derivative of the **source counterterm** even when the elementary label is linear.

Thus each maximal cut is the response to a single classical source in a background. In the interior the first possible mark involves two response branches. The coefficient of a mark with $j$ branches is $-D_\Phi^j\Delta_0/j!$. At the source one instead differentiates $\{S_0,B_{d,0}\}_d$. The same $G_d$ propagates both. This is independent of the gauge group, representation, valence of an interaction, number of outputs or number of derivatives on the source.

For a check through three inputs, put $B_j=[p^j]B_{d,0}$ and use the common $X$ as evaluation point. Then
$$
\begin{aligned}
 [p^2\hbar^0]\{\Gamma_d,W_d\}_d
  &=\{S_0,B_2\}_d+D_\Phi\{S_0,P^\sharp\}_d[\eta_1]
             -\tfrac12D_\Phi^2\Delta_0[\eta_1,\eta_1],\\
 [p^3\hbar^0]\{\Gamma_d,W_d\}_d
  &=\{S_0,B_3\}_d+D_\Phi\{S_0,B_2\}_d[\eta_1]
             +D_\Phi\{S_0,P^\sharp\}_d[\eta_2]\\
  &\quad+\tfrac12D_\Phi^2\{S_0,P^\sharp\}_d[\eta_1,\eta_1]
             -D_\Phi^2\Delta_0[\eta_1,\eta_2]
             -\tfrac16D_\Phi^3\Delta_0[\eta_1,\eta_1,\eta_1].
\end{aligned}
$$
For the quadratic row the factor $1/2$ disappears after polarization. At cubic order dropping the term with $\eta_2$ at the quadratic mark would omit the cut joined to a nonlinear field response.

## 4. Remaining input degrees

The same construction computes nonmaximal rows. One direct procedure uses the ordinary linear source $J$ at fixed insertion test. In the normalized integral with action $A=S_{\rm tot}-B_d$, insert a field by applying
$$
 \Phi_{A,J}+\hbar\,D_J,\qquad
 \Phi_{A,J}=\hbar\, D_J\log Z_A(J)
$$
to the subsequent factors, where $D_J$ has the graded convention fixed by the linear source. This follows by applying $\hbar D_J$ before dividing by $Z_A$. In the field equation replace the fields in $D_\Phi A$ by these ordered operators and act on $1$. Integration by parts gives
$$
 \left(D_\Phi A\right)(\Phi_{A,J}+\hbar D_J,\Phi^\ddagger)\,1=J.
$$
At order $\ell>0$ the new mean enters linearly with coefficient $D_\Phi^2(S_0-B_{d,0})$ evaluated at the forced classical field. All other means and their $J$ derivatives are already known. This follows because each derivative acting on a subsequent factor costs one $\hbar$. The inverse starts at $G_d$ in test degree zero. The ordinary source is fixed by the same calculation at $B_d=0$ with mean $\Phi$. To recover the logarithm use
$$
 D_p W_d=\langle D_p B_d\rangle_{B,J},
 \qquad
 W_d(p)=\int_0^1(D_p W_d)(tp)[p]\,dt .
$$
These equations also give the expectations in §2. A field-independent determinant, when needed, is fixed by the normalized derivative in $p$. This computation uses unrenormalized operator products inside the regulated identities with the same $S_{\rm tot}$ and $B_d$ throughout. Extract finite coefficients only after the [open subtractions](RESPONSE.md#2-loop-and-input-orders).

For example if $S_{\rm tot}=S_0+\hbar S_1+\cdots$ and $B_d=B_{d,0}+\hbar B_{d,1}+\cdots$, keep $S_1$ inclusive of the singular subtraction here. The one-fluctuation-loop term follows from Gaussian integration about the two stationary fields,
$$
 \begin{aligned}
 [\hbar]\Gamma_d(X)
   &=S_1(X)+\tfrac12\operatorname{STr}\log D_\Phi^2S_0(X),\\
 [\hbar]\Gamma_{B,d}(Y)
   &=(S_1-B_{d,1})(Y)
     +\tfrac12\operatorname{STr}\log D_\Phi^2(S_0-B_{d,0})(Y),\\
 W_{d,1}
   &=[\hbar]\Gamma_d(X)-([\hbar]\Gamma_{B,d})(X+\eta)
                  +D_\Phi([\hbar]\Gamma_d)(X)[\eta].
 \end{aligned}
$$
Here $\eta$ is the classical shift of §3. The supertrace is the bosonic trace minus the fermionic trace on the full Hessian, expanding differences of logarithms about the free operator. The common field-independent term cancels. The shift at positive loop order drops out by stationarity. This gives all terms one input below the maximal row with the substitutions of [RESPONSE §3](RESPONSE.md#3-the-inverse-on-local-operators).
