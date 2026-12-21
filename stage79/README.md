# The part of the physical charge that enters the lowest weight

[General formula](boundary.py) · [Direct BMHV cut](../stage58/CHAIN.md) · [Covariant representatives](../stage43/OPERATORS.md) · [Tests](check.log)

## 1. Exhaust the possible sources

Work in the [matched relative point complex](../stage43/OPERATORS.md#3-which-composite-represents-a-holomorphic-word) of an anomaly-free compact gauge theory with any finite-dimensional chiral representation. Use the [effective interactions of Stage 78](../stage78/README.md) and the restored chiral Ward identity. The input $P(\gamma,w_{\dot a})$ is the retained potential with its actual coefficients. The barred scalar is $\gamma_I$. For the adjoint strength $w_{\dot a}{}^A=-\partial_{+\dot a}\mathfrak c^A/2$ the tree physical representative is $\bar\lambda_{\dot a}{}^A$. Work with formal series in the couplings and $\hbar$.

The grading $2J_L-\mathrm{gh}$ is twice the left spin weight minus gauge ghost number. It takes the values $-1,2,0,1$ on $\mathfrak c,\mathfrak b,\gamma,\beta$ respectively. Each plus derivative contributes one. A bare ghost is absent. Thus the lowest weight is zero and the charge lowers weight by one [at every order](../stage43/OPERATORS.md#1-two-expansions). Its whole target at zero is the algebra of invariant polynomials in $\gamma,w_{\dot a}$, all closed. The general weight-one source is the sum of

* an invariant $G$ with one differentiated scalar or one twice-differentiated ghost, all other factors of weight zero,
* $\beta^I u_I(\gamma,w_{\dot a})$ with $u$ any equivariant polynomial in the dual matter representation.

Dotted indices may be free. No higher-weight lift can reach this target.

## 2. Compute the two cuts

On $G$ only the tree gauge variation contributes. Every input is of type $\mathfrak c,\gamma$. A positive-loop term of the [ordered rule](../stage42/eft/COEFFICIENTS.md#2-slot-algorithm) would require a dual input to supply an internal edge of the chain. A term using $P$ requires all touched inputs to be dual. By [the two inhomogeneous transformations](../stage78/TRANSPORT.md#1-from-the-two-spinors-to-one-gauge-variation), the image on $G$ is exactly the invariant part of the ideal
$$
 \left(g\gamma_J(t_A)^J{}_I w_{\dot a}{}^A,\quad
 g C^A{}_{BC}w_{\dot a}{}^B w_{\dot b}{}^C\right).
$$
For necessity vary the exceptional derivative and cancel the homogeneous rotations. For sufficiency replace one indicated generator by the corresponding primitive and average the coefficient tensor over the group.

On $\beta^I u_I$ the tree term is $-u_I\partial^I P$ with $\partial^I=\partial/\partial\gamma_I$. The only dual input is $\beta$. In a gauge fan there are $n$ rails and each uses a distinct dual slot from the ordered Hessians. Only the Hessian of a dual input provides such a slot. Thus $n\le1$. At $n=1$ the internal matter line connects the $\beta$ derivative to a $\gamma$ derivative. A differentiated ghost cannot supply the $\gamma$ end. In the retained BMHV prescription the two orientations give the symmetric colour product. Each has the triangle area $1/2$, and the reversal factor is $1/2$. The two odd ghost orders in the determinant add. Consequently
$$
 \begin{aligned}
 s_1^{\rm rel}(\beta^I\gamma_J)\big|_{\rm pair}
 &=\frac{g^2}{32\pi^2}
       (t_{(A}t_{B)})^I{}_J
       (\partial_{+\dot+}\mathfrak c^A)(\partial_{+\dot-}\mathfrak c^B)\\
 &=\frac{g^2}{16\pi^2}
       (t_A t_B)^I{}_J w_{\dot a}{}^A w^{\dot a B}.
 \end{aligned}
$$
The notation for the pair means the terms acting on both slots before taking invariants. In ordinary BMHV the [ordered propagator](../stage58/CHAIN.md#4-individual-answers-and-their-sum) places the two gaugini on the same line. At coincidence the integral of $1$ over $0<t_D<t_C<1$ is $1/2$. The physical coefficient on $\widetilde\psi_+{}^I\bar\phi_J$ is then $i\sqrt2\,g^2(t_D t_C)^I{}_J/(16\pi^2)$ multiplying $\bar\lambda_{\dot a}{}^C\bar\lambda^{\dot a D}$. The factor $i\sqrt2$ converts $\beta$ to the completed physical fermion. For a complex representation use [the unmarked source subtraction](../stage58/WARD.md#1-finite-source-matching-for-a-complex-representation). This checks the elementary coefficient at the ordinary endpoint. In the matched complex the other scalar occurrences sum to the derivative of $u$. With $\beta$ first there is no interchange sign from the chosen scalar.

The full point relation is therefore
$$
 \boxed{\displaystyle
 s_\hbar^{\rm rel}(\beta^I u_I)
   =-u_I\partial^I P+
     \frac{\hbar g^2}{16\pi^2}
         w_{\dot a}{}^A w^{\dot a B}(t_A t_B)^I{}_J\partial^J u_I .}
$$
Higher powers of $\hbar$ in specified couplings of $P$ or in $u$ are read by convolution. There is no independent higher-loop kernel in this row. The formula is the generalized Konishi relation with the chirality and action signs of [Paper I](../papers/I_dr_axiomatic/sections/s09_general.tex). Compare [Cachazo, Douglas, Seiberg and Witten, (3.10)–(3.14)](https://arxiv.org/pdf/hep-th/0211170#page=28) for an adjoint. The argument here counts cuts on relative sources and includes field-strength dependent $P$.

## 3. Quotient and physical meaning

Quotient the invariants by the two images in §2, coefficientwise with completed sources. This gives **all** point cohomology at weight zero. The product of two weight-zero words in the retained prescription has no connecting contraction. A connected graph with the two words and $v$ further vertices needs at least $v+1$ edges and has at most $v$ emitting slots. The ordinary product descends. One can check the only derivative term in §2 directly. For an invariant $f$ compare the relation for $u_I f$ with the relation for $u_I$ multiplied on the right by $f$. The difference contains
$$
 g^2 w_{\dot a}{}^A w^{\dot a B} (t_A t_B)^I{}_J u_I\partial^J f .
$$
By equivariance, $u_I(t_A)^I{}_K$ is the infinitesimal action on the arguments of $u_K$. Multiply by $g w_{\dot a}{}^A$. Its action on $\gamma$ is in the first ideal of §2 and its action on a strength is in the second. Thus the displayed difference belongs to the derivative image. This proof also works with odd spectators. The physical product uses [the transported contact prescription](../stage43/CONTACTS.md).

In particular take $P=0$ and $u_I=\gamma_I$. The physical supercharge kills the class of the contracted gaugino pair times $\hbar g^2$ by the preceding boundary. More precisely
$$
 \hbar g^2\operatorname{tr}_{\mathcal R}(t_A t_B)
 w_{\dot a}{}^A w^{\dot a B}
 =16\pi^2\, s_\hbar^{\rm rel}(\beta^I\gamma_I).
$$
At $\hbar=0$ a nonzero trace tensor on the left after removing $\hbar g^2$ survives. Set $\gamma=0$ and polarize the two strengths along the same gauge direction with independent odd coefficients. Both ideal generators vanish and the test gives twice the squared-generator trace times their ordered product. Thus even after inverting $g$ the corresponding class is $\hbar$-torsion. A constant quadratic strength is a divergence as an integrated holomorphic potential. The point calculation retains it.

## 4. Independent checks

Run `python3 -B research.py check 79`. [boundary.py](boundary.py) takes the same gauge coefficients and jet tuples as [Stage 42](../stage42/eft/COEFFICIENTS.md#2-slot-algorithm). `Boundary(C,rho,P).matter(u)` returns the tree coefficient and $32\pi^2$ times the one-loop coefficient. `derivative(G)` gives the other tree image. [check.py](check.py) compares these formulas with the full ordered rule and tests the correction to multiplying a relation. The individual colour choices below are checks of the general formula.

For one $SU(2)$ adjoint with $P=0$, invert $g$ for the rank test. With the invariant metric write $x$ for the adjoint scalar after using that metric, $v_{\dot a}=\langle x,w_{\dot a}\rangle$, $s=\langle w_{\dot+},w_{\dot-}\rangle$. The classical quotient is free over $\mathbb C[\langle x,x\rangle]$ on $1,v_{\dot+},v_{\dot-},s$. Indeed the invariant tensors are generated by the metric and volume tensor, and the antisymmetric vector products of $x,w_{\dot+},w_{\dot-}$ vanish by §2. Consequently
$$
 v_{\dot+}v_{\dot-}=\langle x,x\rangle s,\qquad
 v_{\dot a}s=s^2=0 .
$$
Independence follows by setting all three vectors along one fixed unit direction with one even and two odd parameters. The trace for $u=x$ kills exactly the multiples of $\hbar s$. Every other trace contains at least two strengths and hence already lies in that span. [ranks.py](ranks.py) computes the entire covariant images before taking invariants by the difference of Cartan weights zero and two. Through scalar degree six it finds 80 invariant directions before the quotient, 14 after the classical quotient and 10 after inverting $\hbar$.
