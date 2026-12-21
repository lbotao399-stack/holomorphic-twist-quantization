# A single insertion after all lower Ward terms

[Strict convention](README.md) · [Two Legendre transforms](../stage80/CUT.md#1-the-two-legendre-transforms) · [Physical charge](../stage85/JETS.md#1-physical-projection)

Let $I$ denote the local **physical action with tests**, not the signed heat interaction. Write $B_d(I)$ for its entire bare continuation, with the same nonlinear dependence on local inputs as in the open counterterm prescription. In particular $d(B_d)_I\mathcal O$ is the bare operator and the higher derivatives contain the collision counterterms. Use the strict lift to write $B_d(I)=I^\sharp+\mathcal E(I)$. For a continued action $A$ write
$$
 M_d(A)=\tfrac12\{A,A\}_d-\hbar\Delta_d A,\qquad
 d(M_d)_A F=\{A,F\}_d-\hbar\Delta_d F .
$$
Let $D_{<n}(I)$ be the already determined coefficients of the physical local master field below loop order $n$, starting with $\{I,I\}/2$ for $n\ge1$. Use fixed local action coordinates when taking coefficients. Substitution of a prescribed loop-dependent physical action is made by expansion of these maps.

## 1. The residual and its derivative

Insert only
$$
 \boxed{\displaystyle
 R_n(I)=M_d(B_d(I))-d(B_d)_I D_{<n}(I).}                                 \tag{1}
$$
The first term is computed with (3) of [the strict prescription](README.md#2-put-the-regulator-in-the-bv-operator). At $n=1$ the purely lifted bracket cancels. For example the residual then consists, modulo the local Laplacians, of
$$
 \{I^\sharp,\mathcal E\}_d+\tfrac12\{\mathcal E,\mathcal E\}_d
      -d\mathcal E_I(\{I,I\}/2).
$$
The last term uses the continued **variation** including its own counterterms. It is not the variation of just the physical projections of those counterterms.

At any order the marked local vertex for the insertion $\mathcal O$ is
$$
 \begin{aligned}
 d(R_n)_I\mathcal O
 ={}& d(M_d)_{B_d(I)}\,d(B_d)_I\mathcal O
    -d^2(B_d)_I(\mathcal O,D_{<n}(I))\\
    &-d(B_d)_I\, d(D_{<n})_I\mathcal O .
 \end{aligned}                                                       \tag{2}
$$
Take the source tangent with an even total variation and put the test back on the right at the end. The middle term need not vanish around an unresolved bulk. Even if it vanishes at a solution, the last term includes all lower operator subtractions.

## 2. Removing propagation through a single mean shift

Write $\Gamma_d(I)$ for the regulated one-particle-irreducible functional. At a specified mean field and external antifields choose the ordinary linear sources to keep that mean fixed. Use $\langle-\rangle_I$ for this expectation. The change-of-variables identity of [Stage 80 §2](../stage80/CUT.md#2-move-the-cut-from-the-mean-to-the-fields) and stationarity under the Legendre transform give
$$
 \langle R_n(I)\rangle_I=
 \tfrac12\{\Gamma_d(I),\Gamma_d(I)\}_d
      -d(\Gamma_d)_I D_{<n}(I).                                         \tag{3}
$$
Here all external fields and antifields required in the bracket are retained. First combine all terms in (3), then perform physical projection with the prescribed subtractions. The right side becomes $d\Gamma_I(D_{\rm loc}-D_{<n})(I)$ by the sourced action principle of [Paper I](../papers/I_dr_axiomatic/sections/s03_definitions.tex#L87-L104). Its first possible coefficient is $n$ and $d(\Gamma^{(0)})_I=1$ on local inputs since the classical one-particle-irreducible action is $I$. Thus the new local master coefficient is $[\hbar^n]\operatorname{Ren}\lim_{\epsilon\to0}\langle R_n(I)\rangle_I$. This step assumes the regulated action principle and the chosen local open subtractions. It does not assume the regulator preserves supersymmetry.

For an explicit one-label formula denote the connected expectation at fixed ordinary sources by $\langle\ ,\ \rangle_c$. Use $\Phi$ for the integrated fields and $C_{\Phi\Phi}=\langle\Phi,\Phi\rangle_c$ for their connected covariance, including its factor of $\hbar$. Write $V=d(B_d)_I\mathcal O$. Differentiating the constraint on the mean fixes the variation of the ordinary sources as $C_{\Phi\Phi}^{-1}\langle\Phi,V\rangle_c$. Hence the new variation is
$$
 \boxed{\begin{aligned}
 d(D_{\rm loc}^{(n)})_I\mathcal O
 =[\hbar^n]\operatorname{Ren}\lim_{\epsilon\to0}\Big(
 &\langle d(R_n)_I\mathcal O\rangle_I-\hbar^{-1}\langle R_n,V\rangle_c\\
 &+\hbar^{-1}\langle R_n,\Phi\rangle_c
        C_{\Phi\Phi}^{-1}\langle\Phi,V\rangle_c\Big).
 \end{aligned}}                                                       \tag{4}
$$
The products are ordered graded kernel compositions. The last line subtracts the connection by a single propagating mean shift. The middle term is the bulk cut, the first is its derivative including the lift marking. This is the direct ordinary calculation of $s_n$ at a fixed action. Include the derivatives of the lower coefficients along any prescribed positive-loop action shifts. For $Q_n$ use the variable rigid ghost and the two gauge corrections of [Stage 85](../stage85/LOOP.md#1-physical-lift-and-current).

## 3. Consistency before a physical limit

The graded Jacobi identity, $\Delta_d^2=0$ and compatibility with the bracket imply $d(M_d)_A M_d(A)=0$. On two copies of the odd vector $D_{<n}$ the second derivative of $B_d$ vanishes. Substituting (1) into (2) gives the exact identity
$$
 d(M_d)_{B_d(I)} R_n(I)+d(R_n)_I D_{<n}(I)
      =-d(B_d)_I\big(d(D_{<n})_I D_{<n}(I)\big).
$$
The right side is determined by earlier coefficients. This formula also detects dropping a varied counterterm. No factor of $\epsilon$ has been cancelled before the open forests. The same identity holds on an arbitrary finite set of distinct tests, with all source derivatives taken before setting the tests to zero.
