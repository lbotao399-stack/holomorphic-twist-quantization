# The source calculation before taking cohomology

[Heat-kernel conventions](../papers/II_costello_axiomatic/sections/s02_axioms.tex#L181-L282) · [BMHV conventions](../papers/I_dr_axiomatic/sections/s02_axioms.tex#L307-L366) · [Shift equation](SHIFT.md) · [Operator map](OPERATORS.md)

## 1. Source jets and ultraviolet locality

Use the off-shell massless quadratic part as reference. Keep every other coupling as a formal insertion. Let $\mathcal V$ be a sum of local vertices, including $\int\mathcal O_I J^I$ with smooth compactly supported source functions on the right. The $J^I$ have the parities of their operators, and the opposite charges. The coefficient multilinear in $m$ tests is computed over the finite graded algebra with one square-zero parameter per test. Identify equal sources by polarization afterwards. Bulk couplings can first have separate tests too. Set derivatives of constant couplings to zero in the local coefficients. All statements concern local ultraviolet coefficients. No massless adiabatic limit enters.

Take any finite list of monomials of finite jet order, and any finite order in the bulk couplings, sources and loop parameter $\hbar$. There are finitely many graph types. For a connected subgraph with $v$ vertices, $e$ internal lines and $n=e-v+1$ loops, write $\Delta_{\rm can}$ for the engineering dimension without the coupling or test. A line with endpoints of dimensions $d_1,d_2$ has momentum degree $d_1+d_2-4$. This includes algebraic auxiliaries and derivatives of delta functions. At variable rigid ghost, count that coefficient with its dimension on a mixed line. Counting derivative factors at vertices before transferring them to fields or tests gives the upper bound
$$
 \omega=4-\sum_{\substack{j\\\mathrm{external\ fields}}}\Delta_{\rm can}(X_j)
 +\sum_{\substack{v'\\\mathrm{subgraph\ vertices}}}
       \big(\Delta_{\rm can}(\mathcal L_{v'})-4\big).
$$
Indeed the four-dimensional loop measure gives $4n$, the denominators and numerators on lines give $-4e$ plus all internal endpoint dimensions, and the remaining derivatives complete the vertex dimensions. A source vertex of dimension $D$ contributes $D-4$ once. Derivatives on tests and external fields share this budget. For a single insertion in a marginal theory the output density has dimension at most $D$. This argument gives a bound anew at each perturbative coefficient of an effective theory.

Here is how the source statement follows from the local heat-kernel subtraction theorem of Costello (Chapters 2 and 5, as stated in Paper II). Put the tests in the smooth coefficients of the vertices, with the formal parameters in the base. No test has a propagator. In a shrinking cluster with relative positions $y_j$, the Taylor expansion acts on the product of tests and external fields. The remainder after degree $\lfloor\omega\rfloor$ gains at least $\lfloor\omega\rfloor+1$ powers of the cluster radius. With the radial measure the exponent is at least $\lfloor\omega\rfloor-\omega>-1$. For $\omega<0$ use the original tests. In a nested sector do this on inner clusters first, as in the forest proof, taking the radii relative to the parent. A derivative of a test costs exactly one of the Taylor powers. Thus the new terms have the form of products of finitely many derivatives of tests multiplying a local jet at one point. The same power count applies to poles of the dimensionally continued Gaussians, where a radial power changes by a multiple of $\epsilon=(4-d)/2$. Hatted free indices stay open until the subgraph is attached. Poles multiplying hatted tensors are subtracted before the external four-dimensional restriction. In both schemes this gives all diagonals, including contacts of several composite insertions. At one test, integration by parts removes its derivatives and determines the point operator. This last step does not quotient point operators by derivatives.

Adding more test labels and then setting them to zero gives the original coefficient by uniqueness of singular subtraction. The algebra used below is the union of finite polynomial jet spaces at **each** coefficient and the inverse limit in perturbative order. A term of fixed jet order does not require a finite-dimensional invariant truncation. Series of infinite derivative order at a single coefficient would need a separate topology.

## 2. Local master field from separated tests

Write $Q$ for the free four-dimensional BV differential, $P(\varepsilon,L)$ for the propagator from short time $\varepsilon$ to $L>0$ and $\partial_P$ for Wick pairing. With $\Delta_L$ the heat-kernel BV Laplacian let
$$
 \mathcal Z_L(\mathcal V)=
 \lim_{\varepsilon\downarrow0}
 e^{\hbar\partial_{P(\varepsilon,L)}}e^{-(\mathcal V+\mathcal V^{\rm CT}(\varepsilon))/\hbar},
 \qquad W_L=-\hbar\log\mathcal Z_L .
$$
Use the renormalized time-ordered exponential with the full Gaussian in dimensional regularization. There the exterior differential on $\mathcal Z$ is $Q$. On $\mathbb R^4$ the heat version can also be put in this form by adjoining the smooth tail $P(L,\infty)$ on compact tests. The tail satisfies $[\partial_{P(L,\infty)},Q]=\Delta_L$. The integral at infinity and each derivative are finite at coincident points by the heat-kernel bound $t^{-2}$ and its derivatives. Hence
$$
 Q e^{\hbar\partial_{P(L,\infty)}}=e^{\hbar\partial_{P(L,\infty)}}(Q-\hbar\Delta_L).
$$
Equivalently remove this smooth contraction from the dimensionally renormalized exponential to compare at finite $L$. Use gauges with the same four-dimensional inverse in this comparison. A change of gauge is a separate operation.

For arbitrary even $\mathcal V$,
$$
 (Q-\hbar\Delta_L)\mathcal Z_L(\mathcal V)=
 d\mathcal Z_{L,\mathcal V}\big(D_{\rm loc}(\mathcal V)\big),\qquad
 \mathcal E_L(W_L)=dW_{L,\mathcal V}\big(D_{\rm loc}(\mathcal V)\big),
$$
where $d$ on a map denotes its derivative in the interaction, and
$\mathcal E_L(I)=QI+\tfrac12\{I,I\}_L-\hbar\Delta_L I$. The following proof also constructs $D_{\rm loc}$.

* With the full Gaussian, the separated product of two disjoint clusters is their separately renormalized tensor product followed by all pairings between clusters. Between disjoint supports the propagator is smooth and its $Q$-variation as a pairing is zero, since that variation is the canonical delta. This follows from $[\partial_{P_4},Q]=\Delta_{\rm BV}$ for the unregulated four-dimensional propagator $P_4$. Local auxiliary contacts vanish there. In BMHV a difference of lifts on a connecting line is evanescent between regular separated clusters. All cluster pole terms, including evanescent ones, have already been subtracted. Hence the same separated identity holds. Multiple disjoint groups cover the complement of the total diagonal.
* Polarize and induct in the number of vertices. Subtract the right side using the already determined coefficients with fewer vertices. On every such separated region $Q$ acts on one group at a time, so the difference is supported on the total diagonal. At one vertex the same assertion is automatic. In the connected expansion it is a finite-order jet there by §1. At the same arity the undetermined term on the right is the linear insertion at zero interaction. That map is the identity at tree level. Its loops are single-vertex self-contractions, local and removable recursively. This determines the next coefficient with no inversion of a momentum. Undo the smooth tail to obtain the finite-scale identities. They agree for all $L$ by the heat flow.
* On trees the only contact is $[\partial_{P_4},Q]$ on one edge. Removing that edge merges its ends by the BV bracket. Consequently $D_{\rm loc}^{(0)}(\mathcal V)=Q\mathcal V+\tfrac12\{\mathcal V,\mathcal V\}$. With all external BV coordinates present the derivative $d\mathcal Z$ is injective by the same two filtrations. Apply $Q-\hbar\Delta_L$ again. The second derivative on two copies of an odd vector is zero. This gives
$$
 dD_{{\rm loc},\mathcal V}\big(D_{\rm loc}(\mathcal V)\big)=0 .
$$

The proof derives the sourced action principle for these local jets from factorization and subtraction. It does not assume a preserved space of composite representatives. Repeating the separated-support induction on two exponentials with identical physical free pairing gives $\mathcal Z'=\mathcal Z\circ Z$ with $Z$ local and identity at tree level. At the first new order subtract every previously determined dressing, including mixed products of lower differences. The undressed diagonal coefficient gives $Z$ at that order. Injectivity yields
$$
 dZ_\mathcal V D'_{\rm loc}(\mathcal V)=D_{\rm loc}(Z(\mathcal V)).
$$
A change of evanescent bulk continuation requires the same recursion on all source coefficients.

## 3. What to insert in BMHV

For a direct calculation write $Q_d=\{S_{0,2},-\}_d$ for the full regulated free differential and $P_d$ for its gauge-fixed Gaussian inverse. Here $S_{0,2}$ includes the quadratic evanescent terms. With external lifts understood and $\mathcal V_d$ including counterterms, the regulated expression before taking its finite physical projection is
$$
\begin{aligned}
 -\hbar Q_d\mathcal Z_d
 =e^{\hbar\partial_{P_d}}\Big[
 &\big(Q_d\mathcal V_d+\tfrac12\{\mathcal V_d,\mathcal V_d\}_d
                   -\hbar\Delta_d\mathcal V_d\big)e^{-\mathcal V_d/\hbar}\\
 &+\hbar^2\big([\partial_{P_d},Q_d]-\Delta_d\big)e^{-\mathcal V_d/\hbar}\Big].
\end{aligned}
$$
This follows by commuting the linear $Q_d$ once. The next commutator vanishes. The last term is the free master defect with both legs contracted. Indeed, with antifields flattened by the linear gauge shift, the one-antifield block of $[\partial_{P_d},Q_d]$ is the Hessian times its inverse and cancels $\Delta_d$. For two fields, integration by parts in the Gaussian gives
$$
 \left\langle\tfrac12\{S_{0,2},S_{0,2}\}_d XY\right\rangle_{\rm both}
 =\hbar\langle(Q_dX)Y+(-1)^{|X|}X(Q_dY)\rangle .
$$
An exterior $Q_d-Q$ acts only on already regular amplitudes. Extracting one source differentiates all three origins, the insertion lift, the bulk defect and the counterterms. The full matter defect in [Paper I](../papers/I_dr_axiomatic/sections/s09_general.tex#L72-L93) is needed here. The scalar hat identity of [Stage 42](../stage42/eft/REDUCTION.md) only holds after passage to its retained covariance. The updated matter signs are those in the current repository.

## 4. All orders and the remainder at finite scale

At a solution $\mathcal V$ put $s_\hbar=dD_{{\rm loc},\mathcal V}$ and $\mathcal O[L]=dW_{L,\mathcal V}(\mathcal O)$. The scale differential is $s_{\hbar,L}=Q+\{W_L,-\}_L-\hbar\Delta_L$. The constant and linear source equations give
$$
 \mathcal E_L(W_L)=0,\quad s_{\hbar,L}\mathcal O[L]=(s_\hbar\mathcal O)[L],
 \qquad s_\hbar^2=s_{\hbar,L}^2=0 .
$$
For a local input $\mathcal O$ held fixed in the chosen basis let $s_n=[\hbar^n]s_\hbar$. Coefficient extraction gives the explicit subtraction
$$
 dW^{(0)}_{L,\mathcal V} (s_n\mathcal O)=
 [\hbar^n]\,s_{\hbar,L}\mathcal O[L]
 -\sum_{\substack{0\le j<n\\\mathrm{lower\ differential\ orders}}}
 [\hbar^{n-j}]\,dW_{L,\mathcal V}(s_j\mathcal O).
$$
Here the superscript zero takes the full tree part with the classical bulk vertex. Invert this tree dressing in interaction order. This prescription includes action counterterms, operator counterterms and the counterterms of the varied operator. There is no choice of a new subtraction on an internal cut. At two loops the lower terms are the two-loop dressing of $s_0\mathcal O$ and the one-loop dressing of $s_1\mathcal O$.

Higher source coefficients come from the same two equations in §2, before differentiating. The coefficient of a product of distinct tests is the sum over partitions of those tests into nonempty blocks, one block for each argument of a derivative of the outer map. The Koszul sign is the permutation of the ordered tests into the blocks. This retains every coincident-source contact. In general the tangent at zero sources does not intertwine ordinary multiplication.
