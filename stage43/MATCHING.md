# Matching the couplings to all orders

[Marginal sector](../papers/III_twist/ch07_all_loop.tex#L86-L89) · [Earlier counterexample](../stage22/quantum-comparison-repairs.tex#L288-L337) · [Orbit solver](flavour.py) · [Tests](tests/check_flavour.py) · [Output](tests/flavour.log)

Work at fixed $\xi^-=1$, $w=0$. Use the same classical action, constant gauge symmetry and compact flavour symmetries at the endpoints. All changes start in positive loop order. Work in the translation-invariant massless marginal sector of Paper III with $0<r_I<2$, where $r_I$ are the scalar charges. A common choice for cubic potentials is $r_I=2/3$. No local $R$-current identity is needed. Normalize the free two-point part at order zero.

**Claim.** With fixed compact gauge algebra and representation, the remaining coupling is an invariant cubic $\bar W(\hbar)$ modulo the **full** formal flavour group with constant term one. The test in §3 is necessary and sufficient at every precision, even when an infinitesimal stabilizer of the tree cubic moves its first correction. If the bracket and charges can vary formally, the same test applies simultaneously to three tensors satisfying §2. This classification concerns homotopies of the action within the stated sector. Arbitrary source schemes require their additional tangent maps.

## 1. Integrated cochains, including arbitrary component expressions

Pass to the lifted coordinates by [SOURCES](SOURCES.md) and the inverse of the fixed-ghost flows in [SHIFT](SHIFT.md). The reference interactions are retained superfield cubics. The two types of discarded terms are removed as follows.

* A monomial with a positive number of contractible slots, including their derivatives and duals, has the count homotopy of [OPERATORS §3](OPERATORS.md). The homotopy commutes with total derivatives. The retained interaction preserves the count and its bracket anticommutes with the homotopy. Thus this contraction works on integrated cochains with the whole classical differential.
* On $N\ge1$ retained slots polarize and impose total momentum zero. For a given dotted component the free differential sends the exterior symbol for a one-form component on slot $i$ to $-1/2$ times its antiholomorphic derivative symbol. Replace the last exterior symbol by the sum over all slots. Its image is zero. All other $N-1$ symbols and antiholomorphic momenta contract in pairs, by $-2$ times exterior multiplication followed by momentum differentiation, divided by their total positive count. Repeat for the other dotted component. Average the reduction over the polarizations. The survivors have only holomorphic momenta and common exterior degree $j=0,1,2$. At $j=2$ the product of the two sums is exactly the top-component superfield integral, with the Koszul signs from the slot order. This computes cohomology, without imposing superfield form on the original counterterms.

For degree $k=\mathrm{gh}-R$ impose density weight $\Delta_{\rm can}+R/2+k=4+k$ and twisted spin $J_L-R/2=0$. The [field table](../papers/III_twist/appendix_conventions.tex#L52-L72) gives

| bottom | $\mathrm{gh}-R$ | $J_L-R/2$ | weight |
|---|---:|---:|---:|
| $\mathfrak c$ | $1$ | $0$ | $1$ |
| $\mathfrak b$ | $0$ | $1$ | $2$ |
| $\gamma_I$ | $r_I$ | $r_I/2$ | $1+r_I/2$ |
| $\beta^I$ | $1-r_I$ | $1-r_I/2$ | $2-r_I/2$ |

Each exterior symbol lowers degree by one and spin by $1/2$ at fixed weight. Each plus derivative raises spin by $1/2$ and weight by one. For $d_+$ such derivatives the three equations are
$$
 \sum_{\substack{i\\\mathrm{slots}}}(\mathrm{gh}-R)_i=k+j,\qquad
 \sum_{\substack{i\\\mathrm{slots}}}(J_L-R/2)_i=(j-d_+)/2,\qquad
 2N+d_++j=8+2k .
$$
The last follows by subtracting the spin equation from the weight equation. Hence $d_+\le j$ and $j+d_+$ is even by dotted rotations. For $j=0,1$ all slots must be ghosts, with $N=k+j$ and $d_+=j$. The last equation would require $j=2$. Consequently
$$
 j=2,\qquad N+d_+/2=3+k .
$$
For $d_+=2$ there are only ghosts. A single slot and the two-slot integral both vanish by momentum conservation and antisymmetry. For $d_+=0$, subtract twice the spin sum from the degree sum. With $p$ counting each species,
$$
 p_{\mathfrak c}-2p_{\mathfrak b}-p_\beta=k,\qquad
 3p_{\mathfrak b}+2p_\beta+p_\gamma=3 .
$$
This gives the complete free list in the required degrees.

| $k$ | $d_+=0$ | $d_+=2$ after integration by parts |
|---|---|---|
| $-2$ | central $\mathfrak b$ | none |
| $-1$ | $\mathfrak b\mathfrak c,\ \gamma\beta$ | none |
| $0$ | $\mathfrak b\mathfrak c\mathfrak c,\ \mathfrak c\gamma\beta,\ \gamma^3$ | none |
| $1$ | $\mathfrak b\mathfrak c^3,\ \mathfrak c^2\gamma\beta,\ \mathfrak c\gamma^3$ | $\mathfrak c\,\partial_{+\dot a}\mathfrak c\,\partial_+{}^{\dot a}\mathfrak c$ |

A $\gamma\beta$ pair requires equal $r$. A $\gamma^3$ requires total $r=2$. For the derivative triangle the three momenta sum to zero. Every oriented pair determinant is the same up to the permutation sign. Moving odd ghosts supplies the other sign, so the coefficient tensor is symmetric. The determinant at $(1,0),(0,1),(-1,-1)$ is one for the first ordered pair. This cochain is nonzero for every nonzero symmetric tensor by polarization.

## 2. Reduction of solutions and paths

At precision $\hbar^n$ assume the previous coefficients are superfield cubics. The residual of their master equation lies in the free list at degree one. Indeed the classical bracket gives only the quartics in that list. By [Stage 42 §2](../stage42/eft/REDUCTION.md), without assuming the trace vanishes, the only new bulk contact is the triangle. To use this for arbitrary cubic tensors retain the tree bracket and its dressings even when the bracket is nonzero. Removing the ordinary contact collapses an edge onto exactly that bracket. Uncut retained superfield graphs are convergent by the rank bound there, so its dressing is computed by the same retained pairing.

For the order-$n$ correction remove the pair-dependent part as above. At the smallest remaining field number its free differential must equal a superfield representative. A free boundary has zero projection to the common exterior symbols with antiholomorphic momenta zero. Hence that right side vanishes, and the correction at this field number is a representative plus a free boundary. Subtract the boundary by the flow generated by its primitive times $\hbar^n$. The interaction bracket raises field number by one. Its action on the retained representative is again a superfield integral. Repeat at increasing field number. The positive weights bound the field count. This leaves only the degree-zero row, and the order-$n$ equation is the vanishing of the **actual** residual after including that row.

In the order of [Stage 42 §1](../stage42/eft/COEFFICIENTS.md), the three classical conditions on the resulting series are
$$
 C^A{}_{E[B}C^E{}_{CD]}=0,\qquad
 [t_A,t_B]=iC^C{}_{AB}t_C,\qquad
 \gamma_J(t_A)^J{}_I\partial^I\bar W=0 .
$$
Here and below the three tensors may have $\hbar$ coefficients. These equations follow by acting twice on $\mathfrak c,\gamma,\beta$ and taking the respective ghost, matter and potential terms. In the physical compact case the triangle condition is
$$
 \operatorname{tr}_{\mathcal R}(t_{(A}t_Bt_{C)})=0 .
$$
With unrestricted formal brackets include the adjoint contribution. In the input matrices of [charge.py](../stage42/eft/charge.py), contraction against commuting $X^A$ gives
$$
 \operatorname{tr}_{\mathcal R}\big((igX^At_A)^3\big)
 -\operatorname{tr}_{\mathfrak g}\big((g\operatorname{ad}_X)^3\big)=0,\qquad
 (\operatorname{ad}_X)^A{}_C=C^A{}_{BC}X^B .
$$
For the relative sign use the coefficient with one input $\mathfrak b$ in $s_1s_0$. The $\gamma\beta$ term contracts the two matter matrices in $s_1$ against $ig t$ in $s_0$. The $\mathfrak c\mathfrak b$ term contracts the two adjoint matrices against the transpose action on $\mathfrak b$, with opposite sign. Polarizing gives the same symmetric trace as the triangle. The noncompact algebra $[e_0,e_1]=e_1$ in the test separates the two signs. For compact brackets the second trace is zero by skew-adjointness. The full equations, coefficient by coefficient, are also sufficient since no other retained bulk contacts occur.

For a path include its degree-minus-one generator times the differential of the path parameter. First apply the above reduction at each parameter value. Choose linear contractions, so its flows vary smoothly and are the identity at already reduced endpoints. The transformed path equation is preserved by differentiating the same flows, including the parameter derivative of each substitution. At order $n$ remove boundaries of the generator by degree-minus-two terms times the parameter differential. This step leaves its ordinary action unchanged by nilpotence. In increasing field number the same free projection now leaves just
$$
 \mathcal G(\mu)=\int\Omega\wedge[\mu^B{}_A\mathfrak b_B\mathfrak c^A]_{(0,2)},
 \qquad
 \mathcal M(m)=-\int\Omega\wedge[m^J{}_I\gamma_J\beta^I]_{(0,2)} .
$$
To see that the right side stays in the list, a loop containing either bilinear uses every emitting slot. A matter loop uses all its matter slots. A loop through the gauge bilinear leaves only ghost slots as well. A gauge tree attached to such a loop still leaves only ghosts. A local contribution has degree zero and two derivatives on two ghosts. It vanishes by integration by parts. Equivalently a triangle with a bilinear at zero momentum has zero external determinant. There is no higher loop. Thus the path velocity is the classical change of basis of the three tensors. Conversely each such path is generated by these two bilinears. The actions on the lower and upper letters are mutually dual.

On each semisimple factor fix a nonzero coupling, or require bracket and representation corrections divisible by their common factor $g$ and compare after extracting it. Whitehead's lemmas give $H^2(\mathfrak g_{\rm ss},\mathfrak g)=0$ and $H^1(\mathfrak g_{\rm ss},\mathrm{End}\,\mathcal R)=0$. At the first unmatched order the bracket difference is a two-cocycle. Remove the coboundary by $\mu$. The action difference is then a one-cocycle, removable by a matter basis change. Average the primitives over the imposed compact symmetries. In the reductive case an equivariant mixed bracket from the centre to a simple summand would have to act by a scalar derivation after the semisimple brackets are fixed. Substitution in the derivation identity forces the scalar to vanish. For prescribed compact torus action the central bracket is zero and weights are fixed. Indeed in each weight block, if the first correction to an integral generator at order $n$ is $T_n$, exponentiating around the period gives the linear coefficient $2\pi i T_n=0$ in the integral basis. Equivariance already excludes entries between distinct weights. This leaves the flavour Lie algebra $\mathfrak f=\mathrm{End}_{\mathfrak g}(\mathcal R)^R$, restricted to any other required symmetries. At $g=0$ one must keep newly switched-on gauge vertices as separate data.

If algebraic charge deformations are allowed, the full trace equation cannot be replaced by its derivative. For charges $(1,-1,1,-1)$ perturbed at first order by $(1,0,-1,0)$ the linear trace remains zero, the order-one cubic trace is zero, and the order-two cubic trace is $6$. Every further second-order charge change of trace zero contributes zero at that order because all four squared tree charges are one.

## 3. The full formal orbit test

Let $A,B$ be two coefficient columns in the space of invariant cubics, or in the direct sum of the tensor spaces when all three vary. Require $A_0=B_0$. Use the infinitesimal action on these tensors. For $m\in\mathfrak f$ on a cubic it is
$$
 (m\cdot\bar W)(\gamma)=\partial^I\bar W(\gamma)\,m^J{}_I\gamma_J .
$$
At step $n$, $A$ includes all changes already made, with $A_j=B_j$ for $j<n$. Solve a **linear** system for a fresh generator $X$,
$$
 X=\sum_{\substack{1\le i\le n\\\mathrm{loop\ orders}}}\hbar^i X_i,\qquad
 \sum_{\substack{1\le i\le l\\\mathrm{generator\ orders}}}X_i\cdot A_{l-i}
  = B_l-A_l,\qquad 1\le l\le n .
$$
Retain the lower equations even when their right sides are zero. On success replace $A$ by $\exp(X)\cdot A$, through the full target precision. On failure return a left null vector with nonzero pairing against the right side.

**Proof.** If the equations hold then $X\cdot A$ starts at order $n$ and $X^2\cdot A$ starts at order $n+1$. Conversely, compose a putative match with the inverse changes already made and take its logarithm $X$. The operator
$$
 \frac{\exp X-1}{X}=\sum_{\substack{j\ge0\\\mathrm{exponential\ series}}}
       \frac{X^j}{(j+1)!}
$$
is invertible with constant term one. The first nonzero term of $(\exp X-1)A$ equals that of $XA$. This proves necessity also when earlier choices were arbitrary. To pass to the full series, the nonempty sets of matches at each precision are right cosets of stabilizers of the initial column. For fixed precision the images from higher precisions are nested cosets. The logarithms of their stabilizers are images of linear kernels $XA=0$ in a finite-dimensional space. These descending spaces stabilize, and then the nested cosets are equal. Projection between the stabilized nonempty cosets at adjacent precisions is surjective, by choosing the same sufficiently high precision for both. Consistent choices give one formal match. An arbitrary uncorrected infinite product of the finite-step choices need not converge.

**Examples.** For $A=x^3+\hbar y^3$ and $B=A+\hbar^2y^3$, the orbit tangent of $x^3$ contains only $x^2$ times a linear form. Its matrix rank is three, increasing to four with $y^3$ appended. Yet $y\mapsto(1+\hbar)^{1/3}y$ is a match. With $B=A+\hbar^2xyz$ the coefficient functional of $xyz$ at order two kills both $X_2x^3$ and $X_1y^3$, giving pairing one. [The solver](tests/flavour.log) also reconstructs a product of noncommuting changes through order ten. The test is equivariance-sensitive.
