# From an untwisted insertion to every coefficient of the physical charge

[Source calculation](SOURCES.md) · [Gauge shift](SHIFT.md) · [Descent](DESCENT.md) · [Word evaluator](../stage42/eft/COEFFICIENTS.md) · [Matrix test](tests/check_transfer.py)

## 1. Two expansions

Use the [definition in Paper I](../papers/I_dr_axiomatic/sections/s03_definitions.tex#L162-L178). Write $D_k$ for the power of the **commuting supersymmetry ghost** $\xi^-$ in the restored local differential and $s_n$ for the **loop** coefficient. Before specialization,
$$
 \mathbf D(\xi^-)=
 \sum_{\substack{k\ge0\\\mathrm{rigid\ ghost\ powers}}}(\xi^-)^kD_k
 =\sum_{\substack{n\ge0\\\mathrm{loop\ orders}}}\hbar^n s_n(\xi^-),
 \qquad
 D_k^{(n)}=[(\xi^-)^k]s_n(\xi^-).
$$
The conditional ghost-number constraint at fixed $\xi^-=1$ has been replaced by a polynomial identity in [DESCENT §3](DESCENT.md). Work first in the invariant extension with the constant gauge variable $w$. The equation evaluated at $w=0$ is the original Ward identity. On the extended complex take the tangent of the shifted equation. With $\Delta_{\rm can}$ including the coupling dimensions, the increments on a jet are

| operation | $\mathrm{gh}$ | $J_L$ | $\Delta_{\rm can}$ | $R$ with spurions | parity |
|---|---:|---:|---:|---:|---:|
| $D_k^{(n)}$ | $1-k$ | $-k/2$ | $k/2$ | $-k$ | odd |
| $Q_n$ on physical classes | 0 | $-1/2$ | $1/2$ | $-1$ | odd |

The ghost itself has entries $(1,1/2,-1/2,1)$ and is even. The $R$ column records homogeneous coefficient counting when present. It does not assume a conserved Noether current for the $R$ symmetry. The engineering and spin columns follow by stripping the ghost from the total variation. All operators preserve $\Delta_{\rm can}+J_L$. On a connected contribution to $s_n$ with $m$ input fields and $v$ ordinary interaction vertices of valences $a_j$, the number of lines is $n+v$. Hence the number of output fields is
$$
 m-2n+\sum_{\substack{1\le j\le v\\\mathrm{interaction\ vertices}}}(a_j-2).
$$
Count a marked line too. For a local bracket unfold the two vertices before contraction. For graph-generated subtractions unfold the contracted subgraphs as well. In a gauge contribution of order $g^p$ the cubic and quartic gauge vertices supply $p$ in this sum. A potential vertex of degree $k$ supplies $k-2$. Externally specified finite counterterms carry their actual order, valence and coupling, which need not obey an unfolded graph count.

The first three coefficients of $\mathbf D^2=0$ give
$$
 D_0^2=0,\qquad D_0D_1+D_1D_0=0,\qquad
 D_1^2=-D_0D_2-D_2D_0.
$$
Thus $D_1$ defines the physical charge on $H^0(D_0)$. In particular the coefficient $D_2$ need not vanish on representatives. It is not the two-loop charge.

**Current normalization.** Differentiate the physical Gaussian and vertices at $\xi^-=0$. The derivative of the inverse is $-P_d(\partial_{\xi^-}P_d^{-1})P_d$, the two contractions of the differentiated quadratic action on the gauge graph. Keep its one- and zero-contraction terms and the derivatives of the composite counterterms as well. Give this insertion a commuting test $\zeta(x)$. After subtraction of the constant Ward action on the source and of the gauge variation of its lift, the residual local polynomial $A(p)$ in the momentum $p$ of $\zeta$ satisfies $A(0)=0$. With another slot eliminated by conservation,
$$
 A(p)=p_\mu\int_0^1
   \left.\frac{\partial A(k)}{\partial k_\mu}\right|_{k=tp}dt .
$$
Restoring $\partial_\mu\mapsto ip_\mu$ constructs the current and differentiated contacts. In the convention $\delta S=-\int d^4x\,(\partial_\mu\zeta)j_{-,R}^\mu$, for separated insertions and $\zeta$ constant near each of them, the change of variables with weight $\exp(-S/\hbar)$ gives
$$
 -\int d^4x\,(\partial_\mu\zeta)
 \left\langle j_{-,R}^\mu(x)\mathcal O_1\cdots\mathcal O_m\right\rangle
 =\hbar\sum_{\substack{1\le i\le m\\\mathrm{insertions}}}
 (-1)^{|\mathcal O_1|+\cdots+|\mathcal O_{i-1}|}\zeta(x_i)
 \left\langle \mathcal O_1\cdots(D_1\mathcal O_i)\cdots\mathcal O_m\right\rangle .
$$
Here the insertions are renormalized gauge cycles. The remaining lift ambiguity is a $D_0$ boundary. This fixes the action of one supercurrent.

## 2. A contraction that survives the quantum correction

Use a contraction for $D_0^{(0)}$ from [DESCENT §1](DESCENT.md) onto the physical vector space $P$ of invariant, on-shell operators. For any differential $d$ and its induced differential $d_P$, write $\iota,\pi,h$ for inclusion, projection and homotopy with
$$
 \pi\iota=1,\qquad 1-\iota\pi=dh+hd,\qquad
 h^2=h\iota=\pi h=0 .
$$
For example split the cycles into representatives and boundaries, choose preimages of a basis of boundaries, and send a boundary to that preimage. Set $h$ zero on the other two spaces. The choices can be made at fixed weights, covariantly by compact averaging and equivariant complements. To perturb $d$ by $\delta$ with $(d+\delta)^2=0$, use
$$
\begin{aligned}
 \iota'&=(1+h\delta)^{-1}\iota,&
 \pi'&=\pi(1+\delta h)^{-1},&
 h'&=h(1+\delta h)^{-1},\\
 d'_P&=d_P+\pi\delta(1+h\delta)^{-1}\iota.
\end{aligned}
$$
For the verification multiply the homotopy equation on the left by $1+h\delta$ and on the right by $1+\delta h$. The extra term is $h(d\delta+\delta d+\delta^2)h=0$. The side conditions give $\pi'\iota'=1$. Commuting $d+\delta$ through the resulting projection gives the chain identities, and projection of $(d+\delta)\iota'$ gives the last line.

First put $d=D_0^{(0)}$ and $\delta=D_0-D_0^{(0)}$. The geometric inverses converge in $\hbar$. The induced perturbation on $P$ has gauge ghost number one, so vanishes identically. This proves
$$
 H^j(D_0)=0\quad(j\ne0),\qquad H^0(D_0)=P[[\hbar]]
$$
on the **extended invariant** complex with formal couplings understood. Evaluation at $w=0$ gives all the ordinary physical classes. Indeed any classical invariant cycle lifts using this construction. A quantum cycle whose leading class vanishes can be changed by a boundary, divided by $\hbar$, and treated again. Negative ordinary classical BRST cohomology is zero, so a primitive of a boundary divisible by $\hbar$ can also be made divisible by $\hbar$. This proves injectivity and absence of torsion in the physical **BRST** space. No such assertion is made for the supersymmetry cohomology.

Write $\iota_{\rm BRST},\pi_{\rm BRST},h_{\rm BRST}$ for this corrected contraction. Now perturb by $\mathbf D(1)-D_0$. Each new factor after a homotopy lowers ghost number by at least one, bounded below as in DESCENT. A term with $a$ rigid vertices of positive powers $k_1,\ldots,k_a$ and $a-1$ homotopies changes ghost number by
$$
 1-\sum_{\substack{1\le i\le a\\\mathrm{rigid\ vertices}}}k_i .
$$
Only the single $k_1=1$ term can reach $P$. Hence
$$
\boxed{\displaystyle
 Q_\hbar=\pi_{\rm BRST}D_1\iota_{\rm BRST},\qquad
 Q_n=\sum_{\substack{i+j+l=n\\\mathrm{loop\ partitions}}}
 \pi_{\rm BRST}^{(i)}D_1^{(j)}\iota_{\rm BRST}^{(l)} .}
$$
For example the one-loop result includes
$\pi^{(0)}_{\rm BRST}D_1^{(1)}\iota^{(0)}_{\rm BRST}
+\pi^{(1)}_{\rm BRST}D_1^{(0)}\iota^{(0)}_{\rm BRST}
+\pi^{(0)}_{\rm BRST}D_1^{(0)}\iota^{(1)}_{\rm BRST}$.
Both corrections use the gauge Ward insertion. Reading only the coefficient of a ghost in a bare graph can miss them.

## 3. Which composite represents a holomorphic word?

Denote the holomorphic bottom-jet differential by $s_\hbar^{\rm hol}$, given by [Stage 42](../stage42/eft/COEFFICIENTS.md). Take the invariant subalgebra independent of the undifferentiated $\mathfrak c$ and $w$, with differential $s_\hbar^{\rm rel}$. At tree order the undifferentiated ghost terms sum to the constant gauge action. At higher orders every new ghost is differentiated. In a chain each of the two outputs receives a derivative from each determinant. In a potential graph every ghost is at an arm tip, and each arm supplies a positive power of that tip momentum. This proves closure. Setting the bare ghost to zero on **arbitrary** words is not a chain projection. For example [the explicit test](tests/shift.log) consumes $\mathfrak c^A\mathfrak b_A$ at one loop.

In the retained prescription include a word by $\iota$, its literal polynomial in the zero-form components and their plus derivatives. This intertwines the differential by the computation with arbitrary external legs in Stage 42 and [SHIFT §3](SHIFT.md). Here are the quasi-isomorphism checks.

* The pairs in SHIFT contract even at nonzero $w$. The shift gives a second arrow $v\mapsto a_{uv}^{-1}R_w u$. Its anticommutator with the reverse-first-arrow homotopy on the two generators is zero, and the same is true on the duals. Divide the original count homotopy by the positive pair count.
* For a free retained superfield the two form indices give the Koszul differential on the two derivative symbols $\partial_{-\dot+},\partial_{-\dot-}$. Reverse it by differentiating in these symbols and wedging the corresponding form, with the inverse factor of $-1/2$ from $\bar\partial$. Its anticommutator counts form degree plus antiholomorphic derivative degree. Only bottom plus jets remain. The germ statement here is for polynomial jets at one point.
* The undifferentiated ghost and $w$ contract at leading count as in DESCENT. After the other two contractions the remaining inclusion of invariant words is literal. On the quotient by these words solve for a primitive first at zero interaction, then in increasing formal coupling order and finally in loop order. The quotient remains acyclic. At $w=0$ without imposing invariance the same first two contractions work if **all** holomorphic words are retained.

Write $\iota_{\infty,\hbar}$ for $\iota$ followed by the forward source transport to the physical theory. Its factors are the tangent flows of [SHIFT §4](SHIFT.md), the polynomial restoration flows of DESCENT, the linear field substitution, and the inverse differential of $Z$ when $\mathcal Z'=\mathcal Z\circ Z$ changes from the old prescription to the new one. In a computation first stay in the lifted prescription until taking $w=0$ if the new continuation fails to preserve the shift. Use its $\xi^-=0$ tangent on physical classes. Differentiating that change in $\xi^-$ adds a gauge boundary on cycles.

For a relative word $X$ the answer in physical representatives is
$$
\boxed{\begin{aligned}
 \pi_{{\rm BRST},\infty}
   &=\pi_{\rm BRST}\big(1+(\mathbf D(1)-D_0)h_{\rm BRST}\big)^{-1},\\
 \Pi_{{\rm comp},\hbar}X
   &=\pi_{{\rm BRST},\infty}\,\iota_{\infty,\hbar}X,\\
 Q_\hbar\Pi_{{\rm comp},\hbar}X
   &=\Pi_{{\rm comp},\hbar}s_\hbar^{\rm rel}X .
\end{aligned}}
$$
Every inverse starts with the identity in its specified filtration. For example the coefficient of a formal inverse $B^{-1}$ with $B^{(0)}=1$ is obtained successively by
$$
 (B^{-1})^{(n)}=-\sum_{\substack{1\le j\le n\\\mathrm{positive\ loop\ orders}}}
 B^{(j)}(B^{-1})^{(n-j)} .
$$
The last boxed equality holds before taking supercharge cohomology.

**Classical representatives.** One may choose the tree projection by eliminating the symmetric connection jets together with their actual total variations. Set the bare ghost and $w$ to zero first. Their ideal is differential at tree level. Along any dotted polarization the equation $s_0V_{+\dot a}=-(\nabla_{+\dot a}\mathfrak c)-2\bar\lambda_{\dot a}$ then eliminates the corresponding differentiated ghost. Every symmetric derivative of the connection in that direction is zero on this slice. Polarizing back gives
$$
\begin{aligned}
 \mathfrak b_A&\longmapsto -\tfrac14\kappa_{AB} f_{++}{}^B,&
 \gamma_I&\longmapsto\bar\phi_I,&
 \beta^I&\longmapsto \psi_+{}^I/(i\sqrt2),\\
 \partial_{+\dot a_1}\cdots\partial_{+\dot a_d}\mathfrak c^A
 &\longmapsto
 -2\big(\nabla_{+(\dot a_1}\cdots\nabla_{+\dot a_{d-1}}
                 \bar\lambda_{\dot a_d)}\big)^A,\quad d\ge1 .
\end{aligned}
$$
For all other letters replace the plus jets by symmetrized covariant jets with unit-weight symmetrization. The BV terms disappear on passing to the on-shell quotient. There are no remaining positive ghost coordinates after the two eliminations. The degree-zero projection is exactly modulo the Euler equations. The negative part resolves their ideal as in DESCENT. This computes the tree projection up to chain homotopy. If a different contraction was used in §2, the two projections are homotopic since both induce the same map on gauge cycles of the nonpositive truncation: on that truncation negative degrees project to zero and at degree zero both take the on-shell class. Its inclusion is a quasi-isomorphism by the same lowering filtration applied to its quotient. Extend the tree homotopy by the same linear map at every order and add its commutator with the quantum differentials. This changes the leading projection to the displayed one and preserves the chain identity.

The displayed inclusion on invariant words is injective. At leading free order the independent symmetric symbols survive the equations. On a complex null momentum $p_{a\dot a}=\lambda_a\bar\lambda_{\dot a}$ the scalar, the two helicity spinors and the self-dual curvature supply respectively $1,\bar\lambda_{\dot a},\lambda_+,\lambda_+^2$ in their independent species. Each plus derivative supplies $\lambda_+\bar\lambda_{\dot a}$. As the two commuting spinors vary the symmetric dotted powers span every required symbol. Different jet orders separate by homogeneity. The freely generated polynomial and exterior algebras inherit the injection. Relative invariants preserve it. The filtered deformations preserve it by the leading coefficient test.

## 4. Exact part for any original input

This construction works twice. In the absolute fixed-ghost BV calculation take $s_\hbar$ on all point insertions and $\iota_{\infty,\hbar}$ on **all** holomorphic words. In the physical calculation use $Q_\hbar$ on $P$ and $\Pi_{{\rm comp},\hbar}$ on relative words. The following formulas are written for the latter.

At tree order choose $\Pi_{\rm phys}^{(0)},h$ by the contraction in §2 for the inclusion $\Pi_{\rm comp}^{(0)}$. This exists because its quotient is acyclic. Explicitly choose $Y$ lifting a complement to the cycles of the quotient. Then
$$
 P=\Pi_{\rm comp}^{(0)}(\mathrm{relative\ words})\oplus Y\oplus Q_0 Y,\qquad
 h Q_0 y=y,\qquad hY=h\Pi_{\rm comp}^{(0)}=0 .
$$
For formal interactions one may first choose these columns at zero coupling, and replace their second members by the actual tree images. The basis is invertible by its constant term. Compute the physical charge on $Y$ by §2 and on the included words by §3. The single change of basis
$$
 U_\hbar=1+(\Pi_{{\rm comp},\hbar}-\Pi_{\rm comp}^{(0)})\Pi_{\rm phys}^{(0)}
                +(Q_\hbar-Q_0)h
$$
fixes $y$ and takes $Q_0y$ to $Q_\hbar y$. Hence
$$
\begin{aligned}
 U_\hbar^{-1}Q_\hbar U_\hbar &=
 \Pi_{\rm comp}^{(0)}s_\hbar^{\rm rel}\Pi_{\rm phys}^{(0)}
       +Q_0(1-\Pi_{\rm comp}^{(0)}\Pi_{\rm phys}^{(0)}),\\
 \Pi_{{\rm phys},\hbar}&=\Pi_{\rm phys}^{(0)}U_\hbar^{-1},&
 h_{\infty,\hbar}&=U_\hbar h U_\hbar^{-1},\\
 1-\Pi_{{\rm comp},\hbar}\Pi_{{\rm phys},\hbar}
 &=Q_\hbar h_{\infty,\hbar}+h_{\infty,\hbar}Q_\hbar .
\end{aligned}
$$
Multiplying by $Q_\hbar$ gives, on an arbitrary input $\mathcal O$,
$$
\boxed{\displaystyle Q_\hbar\mathcal O
  =\Pi_{{\rm comp},\hbar}s_\hbar^{\rm rel}\Pi_{{\rm phys},\hbar}\mathcal O
     +Q_\hbar h_{\infty,\hbar}Q_\hbar\mathcal O .}
$$
For a noncircular evaluation in a prescribed basis take $U_\hbar^{-1}\mathcal O$, apply the first displayed block using the known word differential and $Q_0$ on $Y$, then multiply by $U_\hbar$. The primitive in the last term is $U_\hbar h Q_0(1-\Pi_{\rm comp}^{(0)}\Pi_{\rm phys}^{(0)}) U_\hbar^{-1}\mathcal O$. Only the $Y$ columns of the ordinary Ward calculation enter this part of $U_\hbar$. The same expressions with the absolute replacements give the full BV remainder. Thus an exact term is computed, not dropped. Unknown finite source normalizations cannot be inferred from the holomorphic word coefficients alone.

## 5. Pages and the scope of the comparison

For a series of input corrections $X_0,\ldots,X_{r-1}$ solving the cycle equations, let $s_n^{\rm rel}$ be the loop coefficients of the word differential. Then
$$
 \sum_{\substack{0\le j\le k\\\mathrm{loop\ partitions}}}
 s_j^{\rm rel} X_{k-j}=0\quad(0\le k<r),\qquad
 d_r[X_0]=
 \left[\sum_{\substack{1\le j\le r\\\mathrm{positive\ loop\ orders}}}
 s_j^{\rm rel} X_{r-j}\right]_{E_r}.
$$
All maps and contractions preserve the $\hbar$ filtration. Reducing the two-sided identities modulo each power and comparing gives all pages and the cohomology with its $\hbar$ torsion. No spectral-sequence convergence claim is needed to obtain the completed chain equivalence.

This is the local operator comparison required at [the last paragraph of Appendix B in Li, Liu and Chang](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/ec86fe6e1cfb36a16fee973d70d6692fa3ca9068/main.tex#L5213), for the anomaly-free perturbative theories, kinetic terms, potentials, chiral charge and finite matching specified here. The chain construction derives physical BRST concentration by using the invariant extension. It does not assume that a chosen subtraction preserves the subspace independent of undifferentiated ghosts. It gives neither a nonperturbative equivalence nor equality of different prescriptions on uncorrected inputs.
