# The holomorphic twist and the quantum supercharge in BMHV

[Canonical transformation](../stage40/README.md) · [Subtraction and the quantum action principle](../papers/I_dr_axiomatic/sections/s02_axioms.tex) · [Operator definition](../papers/I_dr_axiomatic/sections/s03_definitions.tex) · [Chain tensors](../papers/III_twist_axiomatic/sections/s08_fans.tex)

## 1. Statement at the fixed ghost

Use the perturbative theory on flat space with compact gauge group, representation $\mathcal R$, gauge-invariant superpotentials $W,\bar W$ of degree at most three, and constant commuting supersymmetry ghost $\xi=\xi_0\otimes u$ selecting $Q_-$. For the generators $t_A$ on $\mathcal R$ require

$$
\kappa^{\mathcal R}_{(ABC)}
=\tfrac12\operatorname{tr}_{\mathcal R}\big(t_A(t_Bt_C+t_Ct_B)\big)=0 .
$$

Use the matched classical action $S_0'$ of Stage 40 §2. For the literal printed matter action $S_0$, its term $-2i\sqrt2\,FW''\psi_-$ in the classical variation obstructs the assertion already at $\hbar^0$. Pure super Yang–Mills has $S_0'=S_0$.

**Claim.** In Breitenlohner–Maison–’t Hooft–Veltman dimensional regularization (BMHV), $d=4-2\epsilon$, there is a finite prescription for this fixed-ghost theory in which the inclusion of the holomorphic jet complex intertwines the renormalized differentials and induces an isomorphism on cohomology. The coefficient of $\hbar^n$ on the holomorphic jets is the ordered fan of §10 for every $n\ge1$. Here $\hbar$ counts loops. The finite bulk prescription is constructed in §§3–4, with the couplings of the reduced action fixed. The sources are fixed in §11. For the physical charge defined by the coefficient linear in the variable supersymmetry ghost on gauge BRST cohomology, §§12–18 construct a matched representative at fixed nonzero gauge coupling. Take the connected compact group, or impose the remaining finite group invariance separately. Section 19 gives the coefficients on the complementary pairs and the conversion to a prescribed source basis. The construction concerns one chiral supercharge. The specialization at $g=0$ is given at the end of §18.

The renormalization inputs are the local forest subtraction, the sourced quantum action principle and the local change of prescription of Paper I, §§2–3. Work with formal interactions and local jets. Use nonexceptional Euclidean external momenta to compute ultraviolet coefficients. For vertices of valence one or two use the massless quadratic form and expand the vertices as insertions. One can smear the vertices, compute local polynomials with independent inflowing momenta, and set derivatives of constant couplings to zero in those polynomials. No assertion about a massless adiabatic limit is needed.

## 2. Keep the original free Gaussian

Let $T$ be the canonical substitution of Stage 40 §§3–5 on the unshifted fields and antifields. Write $T_{\rm lin}$ for the free linear substitution obtained from the quadratic parts of the two generators at $g=W=\bar W=0$. In particular a mass or linear term in $W$ remains an interaction even if its shear has low arity. The invariant contraction on adjoint indices is $\kappa_{AB}$. Split the canonical action by retaining the massless quadratic part, denoted by the subscript $2$ below. This subscript on actions excludes all superpotential vertices. With $\mathcal E=S_0'-S_{\rm cl}^\sharp$ the full evanescent difference, and $\sharp$ the multiplicative spinor lift along $u$, one has

$$
\begin{aligned}
(TS_0')_2
 &=T_{\rm lin}(S_0')_2
 =(S_{\rm tw,red})_2^\sharp+S_{\mathcal T}^\sharp+(T\mathcal E)_2,\\
TS_0'-(TS_0')_2
 &=I_{\rm hol}^\sharp+T\mathcal E-(T\mathcal E)_2,\\
I_{\rm hol}&=S_{\rm tw,red}-(S_{\rm tw,red})_2 .
\end{aligned}
$$

Here $S_{\mathcal T}$ is the sum of the five pair actions and $S_{\rm tw,red}$ uses the component signs of Stage 40 §6. In particular the density inside $\Omega\wedge[-]_{(0,2)}$ for $I_{\rm hol}$ is

$$
\tfrac g2 C^A{}_{BC}\mathfrak b_A\mathfrak c^B\mathfrak c^C
+ig\mathfrak c^A(t_A)^J{}_I\gamma_J\beta^I+\bar W(\gamma).
$$

$g$ is the gauge coupling and $[t_B,t_C]=i C^A{}_{BC}t_A$. Here $\mathfrak c,\mathfrak b,\gamma,\beta$ are the four superfields of Stage 40 §6, with total parities $1,0,0,1$. The holomorphic volume element is $\Omega=2dx^{+\dot+}\wedge dx^{+\dot-}$. Its integral against $d^2x^-=dx^{-\dot+}\wedge dx^{-\dot-}$ gives $-8\,d^4x$. In a lifted density the underlying integration measure is $d^dx$.

Use the image of the original Lorenz–Feynman graph by $T_{\rm lin}$ **throughout**. This is the graph of the quadratic part of the transformed gauge fermion of Stage 40 §9. Use all components of the inverse of $(TS_0')_2$ on it. The original interacting problem on this graph has interaction

$$
T_{\rm lin} S_0'-(TS_0')_2 .
$$

It does not have interaction $TS_0'-(TS_0')_2$. We will connect the two by a flow of local insertions. Keeping only the latter interaction on this graph with the original counterterms would skip this flow.

For a local interaction $\mathcal V$ including sources write $P_d$ for the whole free covariance with $\hbar$ stripped off and $\partial_{P_d}$ for the second-order operator summing one unordered Wick pairing. Leave arbitrary background fields **and antifields** on the external legs. The renormalized time-ordered exponential $\mathcal Z$ of Paper I is computed from

$$
\mathcal Z_d(\mathcal V)
 =e^{\hbar\partial_{P_d}}e^{-\mathcal V_d/\hbar},\qquad
\mathcal Z(\mathcal V)=\lim_{d\to4}\mathcal Z_d(\mathcal V).
$$

$\mathcal V_d$ includes the chosen bare continuation, all pole terms and finite choices. Work modulo field-independent vacuum constants throughout, including in the insertion space. This notation denotes graph expansions with subtractions. At each loop order, a proper divergent subgraph $\gamma$ is replaced recursively by

$$
-\operatorname{pole}_{\epsilon=0}\left[
 A_\gamma+
 \sum_{\substack{F\ne\varnothing\\\mathrm{proper\ disjoint\ subgraphs\ of}\ \gamma}}
 A_{\gamma/F}\prod_{\eta\in F}S^{\rm CT}_{\eta,\rm sing}\right].
$$

Here $A$ denotes the bare amplitude, $\gamma/F$ contracts the chosen subgraphs, and $S^{\rm CT}_{\eta,\rm sing}$ denotes their already prepared pole vertices, including the source vertices when present. Contract closed hat lines in each prepared subgraph using $\hat g^m{}_m=-2\epsilon$ and $\operatorname{tr}_{\widehat{\mathcal S}}1=1$. Retain its external hats. This recursion includes nesting. Overlapping subgraphs never occur together in a disjoint set.

## 3. Pull back the Ward identity

In this section $Q$ is the four-dimensional **free** BV differential, the bracket with the quadratic reference action of §2. Its extension to the lifted coordinates acts on the physical slots. Denote the bracket with the full quadratic action $(TS_0')_2$ by $Q_d$. Neither $Q_d^2=0$ nor the deletion of $(T\mathcal E)_2$ is assumed. Write $\Delta_d$ for the BV Laplacian, with $\{\Phi^\ddagger_\Lambda,\Phi^\Sigma\}_d=\delta^\Sigma{}_\Lambda$. For the graded commutator of operators, define the difference on the second line by its action on two linear insertions $X,Y$ of parity $|X|,|Y|$:

$$
\begin{aligned}
Q_d e^{\hbar\partial_{P_d}}
 &=e^{\hbar\partial_{P_d}}\big(Q_d-\hbar[\partial_{P_d},Q_d]\big),\\
\big([\partial_{P_d},Q_d]-\Delta_d\big)(XY)
 &=P_d(Q_dX,Y)+(-1)^{|X|}P_d(X,Q_dY)
     -(-1)^{|X|}\{X,Y\}_d .
\end{aligned}
$$

The first commutator is constant-coefficient second order, so the next commutator vanishes. Flatten the linear graph by its canonical shift. In these coordinates $P_d$ contracts fields only. With one antifield argument the field Hessian times $P_d$ gives the canonical delta, so the second line vanishes. With two antifields both contributions vanish. With two fields the last term vanishes.

For two fields, let $\Delta_{0,2}=\tfrac12\{(TS_0')_2,(TS_0')_2\}_d$. On the flattened graph it is the variation of the quadratic field action along the linear field variation $Q_d\Phi$. The Gaussian integration-by-parts identity gives

$$
\begin{aligned}
\langle \Delta_{0,2}\,XY\rangle_{0,d}^{\rm both\ legs\ paired}
 &=\hbar\langle (Q_dX)Y+(-1)^{|X|}X(Q_dY)\rangle_{0,d}\\
 &=\hbar^2\big([\partial_{P_d},Q_d]-\Delta_d\big)(XY).
\end{aligned}
$$

The divergence of the linear field variation multiplies a coincident delta, zero in dimensional regularization. This calculation fixes the sign of the insertion of the free master defect. Inserting it with both legs paired into an exponential gives the differential operator $\hbar^2([\partial_{P_d},Q_d]-\Delta_d)$ on that exponential. A free defect with one or two uncontracted legs is an evanescent polynomial on external legs multiplying a regular amplitude. With one paired leg the other end is a derivative of the full renormalized exponential times one free line at fixed external momentum. Its finite projection is zero. This argument is applied **after** the subtractions of §2.

For the even interaction $\mathcal V_d$ one obtains the full regulated expression

$$
\begin{aligned}
-\hbar Q_d\mathcal Z_d
=e^{\hbar\partial_{P_d}}\Big[&
 \big(Q_d\mathcal V_d+\tfrac12\{\mathcal V_d,\mathcal V_d\}_d
                   -\hbar\Delta_d\mathcal V_d\big)e^{-\mathcal V_d/\hbar}\\
 &+\hbar^2\big([\partial_{P_d},Q_d]-\Delta_d\big)e^{-\mathcal V_d/\hbar}\Big].
\end{aligned}
$$

The cross term $Q_d\mathcal V_d$ includes the free lift defect. The last term restores the doubly paired $\Delta_{0,2}$. The first line together with $\Delta_{0,2}$ is precisely the defect of the full action. The difference $Q_d-Q$ on the **outside** acts on regular external legs and vanishes after restriction.

Write $D_{\rm loc}$ for Paper I's renormalized master insertion as a function of the interaction, the quadratic action being understood. With $d\mathcal Z_{\mathcal V}(X)$ the variation of the exponential under $\mathcal V\mapsto\mathcal V+X$ to first order, the sourced quantum action principle gives

$$
\boxed{Q\mathcal Z(\mathcal V)=d\mathcal Z_{\mathcal V}\big(D_{\rm loc}(\mathcal V)\big).}
$$

The derivative includes the insertion factor $-1/\hbar$. For a source $J$ of parity $|\mathcal O|$ put $\mathcal O J$ in the action and extract its coefficient on the right. At a solution $D_{\rm loc}=0$ the corresponding derivative $dD_{{\rm loc},\mathcal V}(\mathcal O)$ is $s_\hbar\mathcal O$. Before the finite projection the two terms in that derivative arise from

$$
\{S_{\rm tot},[\mathcal O]\}_d-\hbar\Delta_d[\mathcal O]
 -\hbar^{-1}\left(\tfrac12\{S_{\rm tot},S_{\rm tot}\}_d-\hbar\Delta_dS_{\rm tot}\right)[\mathcal O].
$$

Here $S_{\rm tot}=(TS_0')_2+\mathcal V_d$ at zero source and $[\mathcal O]$ includes all source counterterms.

The tangent map $d\mathcal Z_{\mathcal V}$ is injective as a formal insertion map. For the connected exponential $-\hbar\log\mathcal Z$ its first term at zero interaction is the identity at tree order. Invert successively in loop order and interaction order, using independent external BV coordinates. In particular this test does not set equations of motion to zero. Differentiate the boxed equation again along its odd vector field. The graded symmetric second variation on two copies of that field vanishes. Thus

$$
\begin{aligned}
0=Q^2\mathcal Z
 &=d\mathcal Z_{\mathcal V}
 \big(dD_{{\rm loc},\mathcal V}(D_{\rm loc}(\mathcal V))\big),\\
dD_{{\rm loc},\mathcal V}(D_{\rm loc}(\mathcal V))&=0,\\
D_{\rm loc}(\mathcal V)\big|_{\hbar=0}
 &=Q\mathcal V+\tfrac12\{\mathcal V,\mathcal V\}.
\end{aligned}
$$

For the last line every tree cut carrying a hat is evanescent on external data. The absence of an internal integration is essential. Differentiating the middle equation at a zero gives $s_\hbar^2=0$.

## 4. Transport the interaction and the sources

First take the continuation with full free quadratic form and interaction $I_{\rm hol}^\sharp$. Sections 5–10 compute its Ward identity. Compare this prescription with the one retaining **all** of $T\mathcal E$ on the same free graph. The bare difference in the interaction is exactly

$$
T\mathcal E-(T\mathcal E)_2 .
$$

In a tree it vanishes after physical restriction. For these two prescriptions use Paper I's local scheme theorem before imposing the master equation, with all independent sources. If $\mathcal Z'=\mathcal Z\circ Z$, the map $Z$ starts with the identity. Explicitly, set the lower-order terms of $Z$ first, and compare the connected expansions at order $n$. In the expansion by number of vertices, subtract the tree dressings of the already determined differences. The remaining total-diagonal coefficient of $-\hbar\log\mathcal Z'+\hbar\log(\mathcal Z\circ Z_{<n})$ is the order-$n$ vertex of $Z$ after undoing those tree dressings. Equivalently,

$$
\begin{aligned}
&d(-\hbar\log\mathcal Z)_{\mathcal V}\big|_{\hbar=0}(Z_n(\mathcal V))
  =[\hbar^n]\big(-\hbar\log\mathcal Z'(\mathcal V)
       +\hbar\log\mathcal Z(Z_{<n}(\mathcal V))\big),\\
&d Z_{\mathcal V}D'_{\rm loc}(\mathcal V)=D_{\rm loc}(Z(\mathcal V)).
\end{aligned}
$$

Here $[\hbar^n]$ extracts the indicated coefficient and $Z_{<n}$ retains orders below $n$. In particular a change of evanescent vertices is included by treating them as additional insertions. Away from a diagonal they restrict to zero after the lower local differences are subtracted. This is the locality argument for the first equation. The second follows from §3 and injectivity. At a zero, differentiating once more fixes the direction of the source comparison,

$$
 dZ_{\mathcal V}\,s'_\hbar=s_\hbar\,dZ_{\mathcal V},\qquad
 s'_\hbar=(dZ_{\mathcal V})^{-1}s_\hbar dZ_{\mathcal V}.
$$

The operator taking old representatives to new ones is $(dZ_{\mathcal V})^{-1}$. This is the map on the left of a conjugation from the old differential to the new one. The inverse map is found in the same order. Products of an evanescent difference with poles in larger graphs are included in the first equation. Taking the finite part of the difference of **bare vertices** would miss them.

**An evanescent pole inside a second integration.** The [matter-line pole calculation](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/a9d116996015aa79c7e8b477b0605a89c2b69fb1/stage40/evanescent/README.md) contains the kinetic insertion $\hat\gamma^m\hat\partial_m/\epsilon$. To see exactly which part of a prepared graph this can feed, strip its coupling, representation matrix and external vertices. With $\not k=\gamma^M k_M$ and hats and bars denoting the two Clifford projections,

$$
 \not k\,\hat{\not k}\,\not k=2\hat k^2\not k-k^2\hat{\not k},
 \qquad
 \left.\not k\,\hat{\not k}\,\not k\right|_{u,u}=2\hat k^2\bar{\not k}.
$$

Keep the other denominator $(k+p)^2$. For the scalar and vector integrals together, set $\Delta=x(1-x)p^2$ in the following equation. The change $k\mapsto k+(1-x)p$ in the squared-line Feynman formula gives

$$
\begin{aligned}
 &\frac1\epsilon\int\frac{d^dk}{(2\pi)^d}
 \frac{-\hat k^2}{(k^2)^2(k+p)^2}
 \begin{pmatrix}1\\\bar{\not k}\end{pmatrix}\\
 &\quad=\frac{\Gamma(1+\epsilon)}{\epsilon(4\pi)^{2-\epsilon}}
 \int_0^1 dx\,x\,\Delta^{-\epsilon}
 \left(1-\frac{(1-x)^2\hat p^2}{\Delta}\right)
 \begin{pmatrix}1\\-(1-x)\bar{\not p}\end{pmatrix}.
\end{aligned}
$$

Indeed the Feynman weight is $2x$, the fluctuating pair gives $2\epsilon\,\Gamma(\epsilon)/(2\Gamma(3))$ and the mean-square term gives $-(1-x)^2\hat p^2\Gamma(1+\epsilon)/(\Gamma(3)\Delta)$. Mixed fluctuations have $\bar g^{\mu m}=0$. In the scalar entry the two beta integrals are equal by $x\mapsto1-x$, giving

$$
 \frac{\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
 {2\epsilon(4\pi)^{2-\epsilon}\Gamma(2-2\epsilon)}
 (p^2)^{-\epsilon}\frac{\bar p^2}{p^2}.
$$

In the vector entry on the physical external slice the corresponding factor is

$$
 -\bar{\not p}\,\frac{\Gamma(1+\epsilon)\Gamma(2-\epsilon)^2}
 {\epsilon(4\pi)^{2-\epsilon}\Gamma(4-2\epsilon)}(p^2)^{-\epsilon}.
$$

The scalar residue at $\hat p=0$ is $1/(32\pi^2)$, and the vector residue is $-\bar{\not p}/(96\pi^2)$. At two physical momenta $p,p'$ the scalar finite coefficients differ by $\log(p'^2/p^2)/(32\pi^2)$. This is a subtracted vertex **inside** a graph. Its isolated finite coefficient is nonlocal. The locality statement for $Z_n$ concerns the difference with the full lower-order dressings removed. The example uses the pole's Clifford structure only and does not assign it a separate physical $Q_2$.

Now connect the two classical interactions of §2. The canonical substitution $T_{\rm lin}T^{-1}$ has identity linear part. For an explicit path let $T(t)$ use the same two Hamiltonians as $T$ with every coupling-dependent part multiplied by $t$. Then $T(0)=T_{\rm lin},\ T(1)=T$. The path $T(1-t)T^{-1}$ goes from the identity to $T_{\rm lin}T^{-1}$. Its infinitesimal generator $\Psi_t$ is given by

$$
\frac{dT(1-t)}{dt}T(1-t)^{-1}X=\{X,\Psi_t\}.
$$

For a product differentiate each factor and conjugate by the preceding factors. For a single factor $e^{\{-,\Psi\}}$ the generator is $\int_0^1 e^{r\{-,\Psi\}}\dot\Psi\,dr$, where the dot differentiates the path. The homogeneous pieces commute within each Stage 40 factor because the shear contains only fields, and the triangular coefficients are independent of the four translated fields. This gives local generators of arity at least three for cubic potentials. Lower-degree potentials are handled in their formal coupling order. Each term in the path generator has an interaction coupling.

Use the following flow on renormalized local vertices with the **fixed** free graph. In the derivatives with graded arguments, keep variation parameters on the right. Equivalently for the second line vary the entire first equation by the even perturbation $\mathcal O J$ and extract $J$ on the right.

$$
\begin{aligned}
\dot{\mathcal V}&=dD_{{\rm loc},\mathcal V}(\Psi_t),\\
\dot{\mathcal O}&=[J]\,dD_{{\rm loc},\mathcal V+\mathcal O J}(\Psi_t).
\end{aligned}
$$

At tree order the first line is $\{(TS_{\rm cl})_2+\mathcal V,\Psi_t\}$ and the second is $\{\mathcal O,\Psi_t\}$. For the latter equality one must include the parity of $J$ when moving it through the bracket. The even vector field on the first line is the graded commutator of the odd vector field $D_{\rm loc}$ with constant translation by $\Psi_t$ (choose the order giving the displayed sign). Its commutator with $D_{\rm loc}$ vanishes by §3 and graded Jacobi. Therefore the flow preserves $D_{\rm loc}=0$, and its tangent intertwines $s_\hbar$ at both ends. Coefficient by coefficient the solution is obtained by integrating from $0$ to $t$. At fixed coupling order the right side uses lower orders since $\Psi_t$ contains a coupling. Reversing the path gives the inverse. Locality follows at each step from the sourced action principle.

At tree order the endpoint is $T_{\rm lin}S_{\rm cl}$ including its free part. At positive loop orders the flow supplies finite local counterterms. To use the precise endpoint vertices $T_{\rm lin}S_0'$ one uses the same first equation for $Z_n$ with the difference of those vertices from the chosen continuation of $T_{\rm lin}S_{\rm cl}$. Undo $T_{\rm lin}$ on the action and sources and undo its linear graph transformation. This is the original Lorenz–Feynman BMHV problem with the resulting finite prescription. There has been no gauge-independence assumption at nonzero $\epsilon$.

## 5. The only lines between retained vertices

At the starting point of §4 every interaction and every source considered here is a polynomial in the retained coordinates. The free action still contains $(T\mathcal E)_2$. Put $\theta^{\dot a}=dx^{-\dot a}$ at a vertex, $\theta^2=\theta^{\dot+}\theta^{\dot-}$, with $\theta=0$ at an insertion of bottom components. Forms anticommute with odd coefficients. At momentum $q$ let $k_{a\dot a}=i(\sigma^\mu)_{a\dot a}\bar q_\mu$ and $q^2=\bar q^2+\hat q^2$. The first end of a contraction carries $q$, the second $-q$. Stage 40 §§9–10 give the complete nonzero retained block, suppressing the identity on the paired representation:

$$
\begin{array}{c|c}
(X,Y)&q^2P_d(X,Y)\\ \hline
(\mathfrak c^{(0)},\mathfrak b^{(1)\dot a}) & k_+{}^{\dot a}/4\\
(\mathfrak c^{(1)\dot a},\mathfrak b^{(0)}) & k_+{}^{\dot a}/4\\
(\gamma^{(0)},\beta^{(1)\dot a}) & k_+{}^{\dot a}/4\\
(\gamma^{(1)\dot a},\beta^{(0)}) &-k_+{}^{\dot a}/4
\end{array}
$$

The reverse entries follow by graded exchange and $q\mapsto-q$. To check exhaustion, $\mathfrak b^{(2)}=\beta^{(2)}=0$ on the linear graph. The other top components are multiples of $\lambda_-^\sharp,\bar F$. Neither has a retained partner there. The mixed ghost–gaugino line has $\xi_- =0$, the same-chirality projected spinor lines contain $u^{\mathsf T}\hat C\Gamma^m u=0$, and the equal-sign vector lines vanish by $\varepsilon_{++}=\varepsilon_{--}=0$. $\bar F$ pairs only with $F$. The remaining scalar and ghost entries are precisely those in the table. This is where the full inverse, including the mixed ghost line, is needed.

Use the letter pairing $\mathsf M$ of Paper III §8 in superfield coordinates,

$$
\mathsf M_{\mathfrak c^A\mathfrak b_B}=-\mathsf M_{\mathfrak b_B\mathfrak c^A}=-\delta^A{}_B,
\qquad
\mathsf M_{\gamma_I\beta^J}=-\mathsf M_{\beta^J\gamma_I}=-\delta^J{}_I .
$$

For superfields $X,Y$ at the ends $i,j$ of a line let $dx_f^-=\theta_j-\theta_i$, $d^2x_f^-=(\theta_j-\theta_i)^{\dot+}(\theta_j-\theta_i)^{\dot-}$. The table and the component antibracket yield

$$
\begin{aligned}
P_d(X_i,Y_j)
 &=\frac{(-1)^{|X|}}{4q^2}\mathsf M_{XY}\,k_{+\dot a}dx_f^{-\dot a},\\
\Delta_d(X_iY_j)
 &=-\frac{(-1)^{|X|}}8\mathsf M_{XY}\,d^2x_f^- .
\end{aligned}
$$

For example $\{\mathfrak c^{(0)A},\mathfrak b^{(2)}_B\}_d=\delta^A{}_B/8$ and $\{\gamma_I^{(0)},\beta^{(2)J}\}_d=\delta^J{}_I/8$. The mixed one-form terms supply the two cross terms of $d^2x_f^-$. The bracket is taken before imposing the graph. Free $Q$ acts by $\bar\partial=-\theta^{\dot a}\partial_{-\dot a}/2$ on the superfields. Its commutator with one pairing is

$$
\begin{aligned}
[\partial_{P_d},Q](X_iY_j)
 &=\tfrac12 k_{-\dot a}dx_f^{-\dot a}\,P_d(X_i,Y_j)
 =\frac{\bar q^2}{q^2}\Delta_d(X_iY_j),\\
([\partial_{P_d},Q]-\Delta_d)(X_iY_j)
 &=-\frac{\hat q^2}{q^2}\Delta_d(X_iY_j).
\end{aligned}
$$

Here $k_{-\dot a}k_+{}^{\dot a}=-\bar q^2$. This calculation commutes the **external** $Q$ through the whole retained exponential of §3. It is legitimate once that exponential is regular, proved next. It is not a projection of the internal $Q_d$ commutator. In particular it does not replace $\hat{\not q}\not q$ by its scalar part inside an arbitrary graph.

## 6. Uncut graphs and the subtraction of lower insertions

For a connected graph with $v$ vertices, including the operator if present, let $e$ be the number of lines and $n=e-v+1$ its loop number. Each ordinary line contributes a difference of two forms. One cut raises the form degree by one. Only $\partial_{+\dot a}$ derivatives are used at a bottom source. For an arbitrary monomial in these derivatives let $m$ denote their order on the contracted inputs.

Combine the denominators by Feynman parameters $t_f>0$. After completing the quadratic form in the loop momenta, every contraction of two fluctuating holomorphic numerator momenta vanishes:

$$
(\sigma^\mu)_{+\dot a}(\sigma_\mu)_{+\dot b}
 =-2\varepsilon_{++}\varepsilon_{\dot a\dot b}=0,\qquad
 \bar g^{\mu m}=0 .
$$

Thus each ordinary numerator and each holomorphic input derivative uses the stationary current $q_f$ found by minimizing $\sum_{\substack{f\\\mathrm{lines}}}t_fq_f^2$ subject to momentum conservation. A hat numerator is evaluated separately. These equations hold also within any connected subgraph with the other momenta external.

The stationary currents have vertex potentials, with $t_fk_{f,+\dot a}$ a difference of potentials. This follows by varying each independent cycle current. Taking the potentials with their dotted indices raised, contraction into the vertex forms annihilates every ordinary line because $k_{f,+\dot a}k_{f,+}{}^{\dot a}=0$. Subtract a common potential, fixing one vertex. If the contraction vector is zero, all ordinary currents in the holomorphic plane vanish. Otherwise the ordinary forms span a space of dimension at most $2(v-1)-1$. In particular, for a nonzero **uncut** subgraph with a loop,

$$
e\le 2(v-1)-1,\qquad e\ge 2n+1.
$$

This rank estimate holds on any subset with its own vertex differences. A self-line has zero difference. For clarity, on a subgraph the stationary currents are bounded by a constant times the absolute external currents independently of the parameter ratios. For each real component orient the edges by positive flow. Potentials decrease along every oriented edge. A cut at an intermediate potential bounds the edge current by total positive supply. Apply this to each real component before complex linear combination.

After the zero tensor contractions, the uncut scalar integral has ultraviolet degree $4n-2e<0$ on every loop subgraph. Equivalently in an ordered sector, shrinking a set of $e$ parameters with $n$ independent cycles gives radial power $e-2n-1$ at $d=4$. The cycle determinant has order $n$ there by its positive spanning-tree expansion. Successively taking ratios of ordered parameters gives the same test at all nested faces. Bounded current numerators preserve convergence. This proves that the uncut interaction and its one bottom-jet source need no pole counterterms. The test concerns the summed tensor integral after the zero angular moments, not absolute convergence of a polynomial numerator in the unshifted loop variables.

For the local Ward insertion, the ordinary contact in §5 gives $Q I_{\rm hol}+\tfrac12\{I_{\rm hol},I_{\rm hol}\}=0$ in the bulk, and $s_0\mathcal O$ at the source. Indeed the gauge Jacobi identity, the representation identity and $\gamma_J(t_A)^J{}_I\partial^I\bar W=0$ are precisely the three interaction identities. Subtract their full dressings. There remains one hat cut. The following counting argument performs the further subtraction in Paper I, §§3–4.

* The relative forms have dimension $2(v-1)$. Thus $e+1\le2(v-1)$, or $e\ge2n+1$.
* In a cut graph the holomorphic numerator has degree $e-1+m$ and highest left weight $(e-1+m)/2$. All other momentum factors are scalars under four-dimensional rotations. The overall momentum degree at $\epsilon=0$ is
$$
e-1+m+4n+2-2e .
$$
This counts $-\hat q_c^2$ on the cut $c$. Laurent coefficients can carry logarithms, which have weight zero. A **local** polynomial with the stated highest weight requires at least $e-1+m$ powers of momentum.
* Apply this test to the difference in the sourced action principle, after subtracting all lower local insertions. To see that it has the same counts, label the vertices and polarize the input couplings. Replacing a lower cut subgraph with $e'$ lines and $n'$ loops by its local polynomial at equality replaces its $e'-1$ ordinary momenta by exactly $e'-1$ holomorphic derivatives. The outer graph has $e-e'$ lines and $n-n'$ loops. Both the total degree and the left weight are unchanged. Spectator jets on the root carry their original derivatives. Indeed twice the line count equals the sum of the original valences minus the external leg count. With the input word fixed, the total number of its derivatives, including those on the spectators, is fixed too. Form extraction in the rooted case requires external form degree $2(v-1)-e-1$, and in the bulk case $2v-e-1$. This separates coefficients with different available form degree. A local term with $e>2n+1$ is therefore zero. This induction uses locality of the **difference** and makes no assumption of locality for a single cut diagram.

At equality a proper lower insertion, if present, would leave an uncut graph with $e-e'=2(n-n')$ because $e'=2n'+1$. Its numerator vanishes by the rank argument whenever there is an outer line. The same count applies after contracting a bulk triangle. The surviving new polynomial thus comes directly from the saturated cut graphs

$$
\boxed{e=2n+1,\qquad v=n+2,\qquad e+1=2(v-1).}
$$

Every free output of a rooted saturated graph has form degree zero. In an unrooted graph the common two forms remain. This proves the induction also for the types of lower insertions used above. Disconnected components cancel in the logarithm or factor through the bulk Ward identity.

## 7. The bulk triangle and the rooted chain

In a bulk graph direct each line from a $\mathfrak b$ or $\beta$ slot to a $\mathfrak c$ or $\gamma$ slot. Each vertex has at most one outgoing line. Hence $e\le v$ and $n\le1$. Saturation at one loop requires $v=e=3$. A doubled line gives either three forms on the same difference or two proportional ordinary forms by the potential law. Thus the only graph is a triangle. Every vertex emits a line. A matter line can continue only on a matter vertex, so the cycle is pure gauge or pure matter.

For the cyclic orientation $1\to2\to3\to1$ let the output momenta be $p_1,p_2,p_3$ with $p_1+p_2+p_3=0$. The line momenta are $\ell,\ell-p_2,\ell+p_1$. If $t_1,t_2,t_3$ sum to one, the stationary $\ell$ is $t_2p_2-t_3p_1$. The cut at the first line leaves the determinant of the other two momenta in the holomorphic plane,

$$
(\ell-p_2)_{+\dot a}(\ell+p_1)_+{}^{\dot a}
 =t_1 p_{1,+\dot a}p_{2,+}{}^{\dot a}.
$$

Here and below a subscript $+\dot a$ on a momentum denotes the symbol of the corresponding derivative. The other two cuts give the same coefficient with $t_2,t_3$. The scalar integral of $-\hat\ell^2$ per unit simplex measure is $1/(16\pi^2)$ after physical projection, by the radial calculation of §9. The simplex has area $1/2$. Thus the common simplex integral for the sum is $p_{1,+\dot a}p_{2,+}{}^{\dot a}/(32\pi^2)$ up to the common form orientation. A transposition of external labels changes the determinant sign and the sign of the three odd external superfields. The signs cancel. The two possible colour factors after symmetrization are therefore

$$
\operatorname{tr}_{\mathcal R}(t_{(A}t_Bt_{C)})=\kappa^{\mathcal R}_{(ABC)}=0,\qquad
\operatorname{tr}_{\rm ad}(t_{(A}t_Bt_{C)})=0 .
$$

The second equality follows by transposing the three skew adjoint matrices in an orthonormal basis. This proves the bulk master equation at every order for the starting prescription, including mixed and Abelian triangles under §1.

In a rooted saturated graph there are $n+1$ interaction vertices. Write $h$ for the number of lines from the source, called spokes. Two spokes to the same vertex have proportional stationary currents. Their wedge vanishes, also when one is cut. Hence $h\le n+1$. Counting output slots on the interaction vertices gives

$$
\#\mathrm{outputs}\ \le\ 3(n+1)-2(2n+1)+h=h+1-n\le2 .
$$

With fewer than two independent output currents, all ordinary one-forms are multiples in the dotted slot of a single spinor. The uncut factors on the $n+1$ vertex differences then span at most $n+1$ dimensions. The cut adds at most one independent direction to this space, since its two-form uses the same difference. This gives at most $n+2<2n+2$ dimensions for $n\ge1$. Equivalently expand the cut in a dotted basis whose first covector is that spinor. The repeated first covector kills the top product. With zero holomorphic current the ordinary factors already vanish.

Consequently $h=n+1$, every interaction vertex is cubic and every vertex has one spoke. This excludes the linear and quadratic superpotential vertices. The $n$ lines between interaction vertices give a graph of maximum degree two. Each component is a path or a cycle, allowing a single vertex as a path. A cycle has no outputs, so all its currents, including its spokes, are zero by the grounded potential equation. This leaves paths only. The number of paths is $(n+1)-n=1$. This proves the fan classification without a sparsity assumption.

## 8. The sign and coefficient of every cut

Order the lines as $t_0,t_1,u_1,\ldots,t_n,u_n$. The same symbols denote their positive Feynman parameters. Spoke $t_r$ enters vertex $r$ from the source, and $u_r$ runs from $r-1$ to $r$. For a line $f$ write $k_{f,+\dot a}dx_f^{-\dot a}$ for its numerator one-form. Order all vertex volume forms by increasing vertex number.

For signs, put next to each input $X$ its even cubic vertex, with the dual leg $Y$ first in the ordered monomial $YVU$. Let $(S_X)_{VU}$ denote the ordered coefficient of $VU$ in the bilinear part of $s_0X$, i.e. the left derivative in $V$ of the right derivative in $U$. If the coefficient of the ordered vertex in the polarised density inside $\Omega\wedge[-]$ is $H_{YVU}$, then

$$
(S_X)_{VU}=(-1)^{|X|}\mathsf M_{XY}H_{YVU}.
$$

Indeed moving $Y$ to the right gives $(-1)^{|Y|}$ and $\mathsf M_{YX}=-\mathsf M_{XY}$. Polarization cancels the factorials for repeated slots. At cut $t_0$ the contact coefficient is $(-8)(-1/8)=1$ after including the two negative exponential signs from the first vertex and the source. This gives $(S_{X_0})_{\mathsf E U_0}$. At every further vertex the ordinary spoke gives $8/4=2$ times $S_X$ and its one-form. Moving the preceding open slot $U$ through this one-form gives $(-1)^{|U|}$, which cancels the parity sign of its ordinary line to $V$. The additional factor is

$$
\frac{8}{4}\frac14\,\mathsf M_{UV}(S_X)_{VU'}
 =\tfrac12\mathsf M_{UV}(S_X)_{VU'} .
$$

The two forms at this step are in spoke, then chain order. This calculates the factor $2^{-n}$ directly. For any other cut, permute the paired slots of the original monomial into line order once. The permutation is independent of the choice of cut. Every pair has odd total parity. The odd second-order cut therefore crosses $c-1$ odd pairs for the line in position $c$ counting from one. Replacing the line coefficient $1/4$ by $-1/8$ gives the same ratio on any line. Thus the relative sign is $(-1)^{c-1}$, with each cut also carrying $-\hat q_c^2$.

For the top coefficient with the line factors stripped of $1/4,-1/8$ there is a direct exterior-algebra identity. Let $\iota_\varphi$ contract each vertex form with the raised potential of §6, chosen so that its contraction of $d^2x_f^-$ is $t_fk_{f,+\dot a}dx_f^{-\dot a}$ (a simultaneous sign choice of potentials). For cuts at $c<j$ start with both volume forms inserted and every other line ordinary. The degree is $2n+3$ in $2n+2$ variables. Contract the zero product. Each ordinary factor is annihilated, so the two signed top coefficients divided by their own parameters agree. At $t_0$ the cut saturates vertex zero. Each next pair must supply both forms at its new vertex. Consequently, writing $[\ ]_{\rm top}$ for the ordered volume coefficient,

$$
\begin{aligned}
&(-1)^{c-1}
 \left[\prod_{f<c}k_{f,+\dot a_f}dx_f^{-\dot a_f}\ d^2x_c^-
       \prod_{f>c}k_{f,+\dot a_f}dx_f^{-\dot a_f}\right]_{\rm top}\\
&\hspace{12mm}=\frac{t_c}{t_0}
  \prod_{r=1}^n k_{t_r,+\dot a_r} k_{u_r,+}{}^{\dot a_r}.
\end{aligned}
$$

All line products in this equation have the indicated vertex order.

## 9. The projective Feynman integral

The momenta on the output legs at $0,n$ are $p_1,p_2$. For the fractions $\alpha_r,\beta_r$ on the spokes define the tails $a_r$ and prefixes $b_r$ by

$$
\begin{aligned}
a_r&=\sum_{\substack{r\le j\le n\\\mathrm{spokes}}}\alpha_j,&
b_r&=\sum_{\substack{0\le j<r\\\mathrm{spokes}}}\beta_j,&
(a_0,b_0)&=(1,0),& (a_{n+1},b_{n+1})&=(0,1),\\
q_{t_r}&=\alpha_r p_1+\beta_r p_2,&
q_{u_r}&=-a_r p_1+b_r p_2,\\
\nu_r&=a_rb_{r+1}-b_ra_{r+1},&
\mu_r&=\alpha_{r-1}\beta_r-\alpha_r\beta_{r-1}.
\end{aligned}
$$

The convention for the chain momenta gives $q_{t_0}=p_1+q_{u_1}$ and $q_{t_n}=p_2-q_{u_n}$. To compute the determinant take the $n$ chain momenta as independent loop momenta. The cycle matrix $A$ of the denominator quadratic form is tridiagonal. Its diagonal entries are $t_{r-1}+t_r+u_r$ and its adjacent entries are $-t_r$ at $(r,r+1)$ and $(r+1,r)$. Let $U=\det A$. Stationarity gives, for $1\le r\le n$,

$$
(t_{r-1}+t_r+u_r)(a_r,b_r)
=t_{r-1}(a_{r-1},b_{r-1})+t_r(a_{r+1},b_{r+1}).
$$

The scalar equations with the given endpoints imply strict interior positivity. For $a_r$, a nonpositive minimum would contradict the equation or propagate the value zero to the endpoint $1$. A nondecreasing step at a positive entry forces a strictly increasing next step, contradicting the endpoint $0$. Reverse the argument for $b_r$. Thus $a_r$ decreases, $b_r$ increases and $\nu_r>0$. Determinants with the middle vector and the preceding vector give

$$
t_{r-1}\nu_{r-1}=t_r\nu_r=\tau,\qquad
u_r\nu_{r-1}\nu_r=\tau\mu_r .
$$

Consequently all $\mu_r>0$. Conversely, for $\alpha,\beta$ in the interiors of the unit $n$-simplices with $\mu_r>0$, the solution is $t_r=\tau/\nu_r,\ u_r=\tau\mu_r/(\nu_{r-1}\nu_r)$ for any common factor $\tau>0$. The resulting projective region is the interior of

$$
 R_n=\left\{(\alpha,\beta)\in\Delta^n\times\Delta^n\ \middle|\
 \alpha_0/\beta_0\ge\cdots\ge\alpha_n/\beta_n\right\},
 \qquad \Delta^n=\left\{x_r\ge0,\quad
 \sum_{\substack{0\le r\le n\\\mathrm{spokes}}}x_r=1\right\}.
$$

Use the closure at vanishing denominators. The endpoint minor of $A$ gives $b_1=t_1\cdots t_n/U$. Since $b_1=\nu_0$, this proves $U=\tau^n/\prod_{r=0}^n\nu_r$. For the Jacobian differentiate the $2n$ stationarity equations. Their derivative in $(a_r,b_r)_{r=1}^n$ has determinant $U^2$. At fixed $t_0$ the derivative in $(t_r,u_r)_{r=1}^n$ is block lower triangular with diagonal columns $(a_r-a_{r+1},b_r-b_{r+1})$ and $(a_r,b_r)$. The block determinants are $\nu_r$. The change from independent simplex coordinates to tails and prefixes has unit absolute determinant. Finally $\partial t_0/\partial\tau=1/\nu_0$ at fixed fractions. Hence

$$
\left|\det\frac{\partial(t,u)}{\partial(\tau,\alpha,\beta)}\right|
 =\frac{U^2}{\prod_{r=0}^n\nu_r}
 =\frac{\tau^{2n}}{\prod_{r=0}^n\nu_r^3}.
$$

This is only the common scale of homogeneous Feynman parameters. Use the projective section $\tau=1$ below. The determinant in §8 gives

$$
 k_{t_r,+\dot a}k_{u_r,+}{}^{\dot a}
 =\nu_r p_{1,+\dot a}p_{2,+}{}^{\dot a},\qquad
 \frac{t_c}{t_0}\prod_{r=1}^n\nu_r
 =\frac{t_c}{\tau}\prod_{r=0}^n\nu_r .
$$

To keep external hats, let $\Delta=\sum_{\substack{f\\\mathrm{lines}}}t_f q_f^2$ evaluated on the stationary currents. In the shifted denominator the remaining quadratic form is $A$ on the $n$ fluctuating momenta. The coefficient vector of the fluctuating part of line $c$ is the corresponding row of the cycle incidence matrix. Its contraction through $A^{-1}$ is $\partial_{t_c}\log U$, by differentiation of the determinant. The derivative is taken **before** choosing the section.

Use the identity for $e$ denominators $D_f$,

$$
\frac{1}{\prod_f D_f}
 =\Gamma(e)\int_{t_f\ge0}
 \frac{\delta(1-\sum_{\substack{f\\\mathrm{lines}}}t_f)\prod_fdt_f}
 {(\sum_{\substack{f\\\mathrm{lines}}}t_fD_f)^e} .
$$

The shifted scalar integral in $nd$ dimensions, with Euler gamma function $\Gamma$, has radial factor $\Gamma(e-nd/2)\Delta^{nd/2-e}/\Gamma(e)$. A pair of fluctuating momenta replaces this by $\Gamma(e-nd/2-1)\Delta^{nd/2+1-e}/(2\Gamma(e))$ times the inverse quadratic form and the metric. This follows by radial integration of $r^{nd-1}$ and $r^{nd+1}$ and division of the second integral by $nd$. The hat trace of the negative numerator is $-(d-4)=2\epsilon$. For $e=2n+1$, the contribution of $-\hat q_c^2$ after integration, before multiplying the ordinary numerator, is

$$
\frac{U^{-d/2}}{(4\pi)^{nd/2}}
\left[
 \epsilon\Gamma(n\epsilon)\,\partial_{t_c}\log U\,\Delta^{-n\epsilon}
 -\Gamma(1+n\epsilon)\,\hat q_c^2\,\Delta^{-1-n\epsilon}
\right].
$$

On the right $\hat q_c$ is the stationary hat current, linear in $\hat p_1,\hat p_2$. The two terms each have homogeneity $-2n-1$ in the parameters. The ordinary numerator has homogeneity zero. Inserting the Jacobian and integrating the projective delta therefore evaluates the product at $\tau=1$, with no residual factor. Indeed for $B=\sum_{\substack{f\\\mathrm{lines}}}t_f|_{\tau=1}$ one has $\int_0^\infty d\tau\,\tau^{-1}\delta(1-B\tau)=1$.

Since $U$ has degree $n$, the first terms sum with $\sum_{\substack{c\\\mathrm{cuts}}}t_c\partial_{t_c}\log U=n$. Combining the two terms gives the following scalar density on $R_n$ after stripping the endpoint determinant to power $n$ and the input polynomial:

$$
\boxed{\displaystyle
\frac{\Gamma(1+n\epsilon)}{(4\pi)^{nd/2}}
\left(\prod_{r=0}^n\nu_r^{-\epsilon}\right)
\Delta^{-n\epsilon}\left(1-
\frac{\sum_{\substack{c\\\mathrm{cuts}}}t_c\hat q_c^2}{\Delta}\right).}
$$

To justify the finite projection take real Euclidean invariants first. The ratio is in $[0,1]$ and $\nu_r=\alpha_r b_r+a_r\beta_r\ge\alpha_r\beta_r$, $\nu_r\le1$. Thus

$$
\Delta\ge \sum_{\substack{0\le r\le n\\\mathrm{spokes}}}q_{t_r}^2
 \ge (p_1+p_2)^2/(n+1)>0 .
$$

The currents are bounded. Also $u_r\le1/(\nu_{r-1}\nu_r)$, so $\Delta$ is bounded above by a constant times $\prod_r\nu_r^{-2}$. For $|\operatorname{Re}\epsilon|<1/(2n+1)$ on compact subdisks the integrand is dominated by a constant times $\prod_r(\alpha_r\beta_r)^{-(2n+1)|\operatorname{Re}\epsilon|}$ with an integrable uniform exponent below one. The individual first terms obey the same bound since $0\le t_c\partial_{t_c}\log U\le1$ by the positive multilinear spanning-tree polynomial. This gives regularity at zero and continuation of the tensor coefficients. On taking the constant Laurent coefficient and then setting $\hat p_i=0$, the density is exactly $(16\pi^2)^{-n}$. Permuting the simultaneous coordinates of both simplices tiles their product by $(n+1)!$ cells up to null sets. Hence

$$
\operatorname{vol}R_n=\frac{1}{(n!)^2(n+1)!}.
$$

## 10. The coefficients on words

Return to the physical letter coordinates of Stage 40,
$\mathfrak c^A,\ \tilde f_{++A}=-4\mathfrak b^{(0)}_A,\ \bar\phi_I=\gamma_I^{(0)},\ \tilde\psi_+{}^I=i\sqrt2\beta^{(0)I}$. In a bottom word $\mathfrak c^A$ denotes $\mathfrak c^{(0)A}$. The ordered tensors $S_X$ of §8 are taken from

$$
\begin{aligned}
s_0\mathfrak c^A&=\tfrac g2 C^A{}_{BC}\mathfrak c^B\mathfrak c^C,\\
s_0\tilde f_{++A}&=g C^C{}_{AB}\mathfrak c^B\tilde f_{++C}
       -2\sqrt2g\,\bar\phi_J(t_A)^J{}_I\tilde\psi_+{}^I,\\
s_0\bar\phi_I&=ig\mathfrak c^A\bar\phi_J(t_A)^J{}_I,\\
s_0\tilde\psi_+{}^I&=-ig\mathfrak c^A(t_A)^I{}_J\tilde\psi_+{}^J
                       -i\sqrt2\,\partial^I\bar W ,
\end{aligned}
$$

where $\partial^I$ differentiates with respect to $\bar\phi_I$. The transformed pairing is

$$
\mathsf M_{\mathfrak c^A\tilde f_{++B}}=-\mathsf M_{\tilde f_{++B}\mathfrak c^A}=4\delta^A{}_B,\qquad
\mathsf M_{\bar\phi_I\tilde\psi_+{}^J}=-\mathsf M_{\tilde\psi_+{}^J\bar\phi_I}=-i\sqrt2\delta^J{}_I .
$$

Each rescaling of an internal slot occurs once in the denominator of a vertex and once in the numerator of a pairing. For $\mathcal O=X_1(x_1)\cdots X_m(x_m)$, positions denote formal Taylor shifts in the holomorphic plane at a common point. Choose an ordered list $r=(r_0,\ldots,r_n)$ of distinct positions. $\epsilon_{\rm K}(r)$ is the Koszul sign for bringing this list to the front, leaving $\mathcal O_{\widehat r}$ in the original spectator order. Set $x(\alpha)=\sum_{\substack{0\le j\le n\\\mathrm{spokes}}}\alpha_j x_{r_j}$ and likewise for $\beta$. The output species and slots are $\mathsf E,\mathsf E'$. Sections 6–9 give the coefficient $Q_n$ on this reduced complex:

$$
\boxed{\begin{aligned}
Q_n\mathcal O={}&
\frac{1}{2(32\pi^2)^n}
\sum_{\substack{r\\\mathrm{ordered\ distinct\ positions}}}
\epsilon_{\rm K}(r)
\sum_{\substack{\mathsf E,\mathsf E'\\\mathrm{output\ species}}}
 (S_{X_{r_0}}\mathsf M S_{X_{r_1}}\cdots\mathsf M S_{X_{r_n}})_{\mathsf E\mathsf E'}\\
&\quad\times\int_{R_n} d^n\alpha\,d^n\beta\
 (\partial_{+\dot a}\otimes\partial_+{}^{\dot a})^n
 \mathsf E(x(\alpha))\,\mathsf E'(x(\beta))\,\mathcal O_{\widehat r}.
\end{aligned}}
$$

The tensor slots in the matrix product are contracted in chain order. Each power of the indicated operator acts with a fresh dotted contraction on the two displayed outputs. Reversing the chain corresponds to $(\alpha_j,\beta_j)\mapsto(\beta_{n-j},\alpha_{n-j})$ and describes the same Wick pairing. More explicitly each reversed $\mathsf M$ gives a minus sign and reversing the determinant gives $(-1)^n$. The vertex transpositions give the product of the input and output Koszul signs. To see this, assign parities to the left and right slots of vertex $j$. Their sum is $1+|X_{r_j}|$ modulo two and the two ends of each internal pairing sum to one. Substitution gives the sum of the products of the two slot parities over vertices equal modulo two to $\sum_{\substack{i<j\\\mathrm{input\ pairs}}}|X_{r_i}||X_{r_j}|+|\mathsf E||\mathsf E'|$. This proves the factor $1/2$. Vertex label permutations cancel the exponential factorial. For $n\ge m$ the sum is empty.

For an input derivative at spoke $j$ the substitution is $\alpha_j\partial_{+\dot a}\otimes1+\beta_j1\otimes\partial_{+\dot a}$. This follows from $q_{t_j}$ and the vanishing fluctuation contractions of §6. In particular for $n=1$, $\alpha_0\ge\beta_0$ and

$$
\begin{aligned}
 (S_{\bar\phi_I}\mathsf M S_{\tilde\psi_+{}^J})_{\mathfrak c^C\mathfrak c^E}
 &=(ig)(-i\sqrt2)(ig)(t_C)^K{}_I(t_E)^J{}_K
 =i\sqrt2 g^2(t_C)^K{}_I(t_E)^J{}_K,\\
 Q_1(\bar\phi_I\tilde\psi_+{}^J)
 &=\frac{i\sqrt2 g^2}{64\pi^2}(t_C)^K{}_I(t_E)^J{}_K\,
 \partial_{+\dot a}\mathfrak c^C\,\partial_+{}^{\dot a}\mathfrak c^E .
\end{aligned}
$$

The right derivative in the second vertex accounts for the sign of $ig$. For $n=2,3$ the ordered tensors in the pure vector channel include

$$
\begin{aligned}
 (S_{\mathfrak c^A}\mathsf M S_{\tilde f_{++B}}\mathsf M S_{\tilde f_{++C}})_{\mathfrak c^D\mathfrak c^E}
 &=16g^3 C^A{}_{DF}C^F{}_{BG}C^G{}_{CE},\\
 (S_{\mathfrak c^A}\mathsf M S_{\tilde f_{++B}}\mathsf M S_{\tilde f_{++C}}
 \mathsf M S_{\tilde f_{++H}})_{\mathfrak c^D\mathfrak c^E}
 &=64g^4 C^A{}_{DF}C^F{}_{BG}C^G{}_{CJ}C^J{}_{HE},\\
\operatorname{vol}R_1&=\tfrac12,\qquad
\operatorname{vol}R_2=\tfrac1{24},\qquad
\operatorname{vol}R_3=\tfrac1{864}.
\end{aligned}
$$

A chain can contain at most one $\bar W$ vertex. Once such a vertex is crossed the open slot is $\gamma$, so the next vertex needs a $\beta$ slot. The possible open slots thereafter are $\gamma$ or $\mathfrak c$, and after $\mathfrak c$ only $\mathfrak c$ is possible. Thus the only coupling contents at positive loop order are $g^{n+1}$ and $g^n$ times the cubic tensor of $\bar W$.

## 11. The comparison on local operators

Let $\iota$ include the bottom holomorphic jets at the starting point of §4. The computation proves an equality of insertions, since it allowed arbitrary external BV coordinates. Denote the differential in §10 including its classical part by $s_\hbar^{\rm hol}$, and the total renormalized differential at the starting point by $s_\hbar$. Then

$$
s_\hbar\iota=\iota s_\hbar^{\rm hol},\qquad
\sum_{\substack{0\le j\le n\\\mathrm{loop\ orders}}}
 Q_j Q_{n-j}=0 .
$$

Here $Q_0$ means §10's classical derivation on the reduced complex, prolonged by the holomorphic derivatives. The second identity follows by injectivity of $\iota$ and §3. In particular the terms at orders two and three are

$$
Q_0Q_2+Q_1^2+Q_2Q_0=0,\qquad
Q_0Q_3+Q_1Q_2+Q_2Q_1+Q_3Q_0=0 .
$$

To check that the inclusion is a quasi-isomorphism, first take tree order. For each pair $s_0 u=a_{uv}v,\ s_0 v=0$ of Stage 40 §5, the map $v\mapsto u/a_{uv},\ u\mapsto0$ and its corresponding map on the dual pair invert the two arrows. Explicitly $s_0v^\ddagger=(-1)^{|u|}a_{uv}u^\ddagger$ for the action $a_{uv}v u^\ddagger$, so use $u^\ddagger\mapsto(-1)^{|u|}v^\ddagger/a_{uv}$. Extend to jets and then by the graded Leibniz rule. Its anticommutator with $s_0$ counts pair variables. Divide by that count on positive count and put zero on count zero.

For each remaining superfield the linear jet complex is the Koszul complex for the two independent derivative symbols $\partial_{-\dot+},\partial_{-\dot-}$. The one-form entries map onto the corresponding derivatives of the bottom entry and the two-form maps onto their antisymmetric relation, with the coefficients of $-\theta^{\dot a}\partial_{-\dot a}/2$. To check exactness, in the polynomial ring in all four derivative symbols,

$$
 \partial_{-\dot+}X+\partial_{-\dot-}Y=0
 \quad\Longrightarrow\quad
 (X,Y)=(-\partial_{-\dot-}Z,\partial_{-\dot+}Z).
$$

The last arrow is injective and the quotient by both derivative symbols is the holomorphic polynomial ring. The same check on polynomials of jets follows by splitting the linear exact summands into pairs and applying the preceding count. The interacting differential preserves the subalgebra of bottom holomorphic jets. Filter the quotient by the formal interaction order. Its leading complex is acyclic by this calculation. Given a closed series, subtract a primitive of the first coefficient and repeat. Equivalently for cubic vertices use the increasing field order, treating the lower superpotential vertices perturbatively. Repeating on the quotient in $\hbar$ proves the quantum assertion. No inverse spacetime derivative occurs.

The tree projection in this proof can be taken to kill the pairs, positive form components and antiholomorphic jets. Indeed the nonlinear part is a product of superfields and preserves the ideal of positive form degree or positive antiholomorphic derivative count. On the original variables include $T$ in this projection, giving $\pi_\infty$. In particular

$$
\begin{aligned}
\pi_\infty V_{+\dot a}{}^A&=0,&
\pi_\infty\bar\lambda_{\dot a}{}^A&=-\tfrac12\partial_{+\dot a}\mathfrak c^A,\\
\pi_\infty\tilde f_{++A}&=-4\mathfrak b_A^{(0)},&
\pi_\infty\tilde\psi_+{}^I&=i\sqrt2\beta^{(0)I},\\
\pi_\infty(\nabla_{+\dot a}X)&=\partial_{+\dot a}\pi_\infty X .
\end{aligned}
$$

The first two identities use $\bar\lambda'=\bar\lambda+\nabla_+\mathfrak c/2$. The curvature identity uses the antifield shift even though $\pi_\infty f_{++}=0$.

For an explicit quantum projection, let $P_{{\rm ac},\infty}$ be the tree contracting homotopy, with tree inclusion $\iota$ and tree projection $\pi$ in the transformed variables. Use the pair maps above on the free quotient and correct for the interaction by the same geometric series as below. Normalize $P_{{\rm ac},\infty}\iota=0,\ \pi P_{{\rm ac},\infty}=P_{{\rm ac},\infty}^2=0$. Set $\delta=s_\hbar-s_0$ at the starting point. The geometric series inverse exists because $\delta$ has positive loop order. With $\pi_\hbar$ the new projection and $P_{{\rm ac},\infty,\hbar}$ the new homotopy,

$$
\begin{aligned}
\pi_\hbar&=\pi(1+\delta P_{{\rm ac},\infty})^{-1},&
P_{{\rm ac},\infty,\hbar}&=P_{{\rm ac},\infty}(1+\delta P_{{\rm ac},\infty})^{-1},\\
\pi_\hbar\iota&=1,&
\pi_\hbar s_\hbar&=s_\hbar^{\rm hol}\pi_\hbar,\\
s_\hbar P_{{\rm ac},\infty,\hbar}
 +P_{{\rm ac},\infty,\hbar}s_\hbar&=1-\iota\pi_\hbar .
\end{aligned}
$$

For example multiply the last equality on the right by $1+\delta P_{{\rm ac},\infty}$ and on the left by $1+P_{{\rm ac},\infty}\delta$. The two sides reduce to the tree homotopy identity using $s_0\delta+\delta s_0+\delta^2=0$ and $P_{{\rm ac},\infty}\delta\iota=0$.

Compose $\pi_\hbar$ with the inverse source transports of §4, and $\iota$ with their forward transports. Denote these by $\mathcal T_{\rm twist,\hbar}$ and $\iota_{\infty,\hbar}$. Write $s_\hbar^{\rm phys}$ for the original fixed-ghost **total** differential with the resulting bulk prescription. Then

$$
\begin{aligned}
\mathcal T_{\rm twist,\hbar}s_\hbar^{\rm phys}
 &=s_\hbar^{\rm hol}\mathcal T_{\rm twist,\hbar},&
s_\hbar^{\rm phys}\iota_{\infty,\hbar}&=\iota_{\infty,\hbar}s_\hbar^{\rm hol},\\
\mathcal T_{\rm twist,\hbar}\iota_{\infty,\hbar}&=1,&
\mathcal T_{\rm twist,0}&=\pi_\infty .
\end{aligned}
$$

The homotopy transports by conjugation. These identities give inverse maps on cohomology and every $\hbar$-filtration page starting at the classical cohomology. For the source prescription of Paper III §6, let $\iota_\infty=\iota_{\infty,0}$ and use

$$
\begin{aligned}
dZ^{\rm tw}&=\big(1+\iota_\infty(\mathcal T_{\rm twist,\hbar}-\pi_\infty)\big)^{-1},\\
\mathcal T_{\rm twist,\hbar}dZ^{\rm tw}&=\pi_\infty,\\
\pi_\infty(dZ^{\rm tw})^{-1}s_\hbar^{\rm phys}dZ^{\rm tw}
 &=s_\hbar^{\rm hol}\pi_\infty .
\end{aligned}
$$

The second line follows by multiplying on the right by the inverse and using $\pi_\infty\iota_\infty=1$. This redefinition acts on composite sources, with no change to the zero-source action.

## 12. The physical charge and the rigid ghost

On the reduced jets the subspace of constant-gauge invariants independent of the undifferentiated $\mathfrak c$ is preserved. At tree order the only undifferentiated ghost terms add to the infinitesimal gauge action. At positive order every produced ghost is differentiated at least once by §10, and all tensors are equivariant. In physical letter notation use symmetrized covariant jets, with dotted indices symmetrized with weight one,

$$
\partial_{+\dot a_1}\cdots\partial_{+\dot a_k}\mathfrak c^A
\ \longleftrightarrow\
-2\nabla_{+(\dot a_1}\cdots\nabla_{+\dot a_{k-1}}
 \bar\lambda_{\dot a_k)}{}^A,\qquad k\ge1 .
$$

For the other three letters use $\nabla_{+(\dot a_1}\cdots\nabla_{+\dot a_k)}$. These are tree representatives of the projected jets by §11. On the quantum-completed section, §10 computes the full action on their labels. For example the one-loop term on the coincident matter pair in these labels reads

$$
\frac{i\sqrt2 g^2}{16\pi^2}(t_C)^K{}_I(t_E)^J{}_K
 \bar\lambda_{\dot a}{}^C\bar\lambda^{\dot a E}.
$$

For the definition of $Q_\hbar$ on physical operators in [Paper I §3](../papers/I_dr_axiomatic/sections/s03_definitions.tex), keep the variable $\xi^-$ multiplying $Q_-$. First record the transfer when the [relative BRST hypotheses](../stage23/physical-ward-identity.md) hold. Sections 14–18 give a construction that does not require the quantum comparison to preserve that module. In this preliminary calculation take a polynomial restored Ward family on a preserved relative module with the fixed-ghost specialization and source comparison above. The relative module uses constant-gauge invariants without the undifferentiated gauge ghost, on bounded jet sectors. Assume its classical BRST contraction onto ghost number zero. The following calculation displays exactly where these hypotheses enter.

Write $\mathbf D(\xi^-)=\sum_{\substack{k\ge0\\\mathrm{rigid\ ghost\ powers}}}(\xi^-)^kD_k$ for the variable-ghost quantum differential. Thus $\mathbf D(1)=s_\hbar^{\rm phys}$ on the module, and $\mathrm{gh}(D_k)=1-k$. Its square gives

$$
D_0^2=0,\qquad D_0D_1+D_1D_0=0,\qquad D_1^2=-D_0D_2-D_2D_0 .
$$

Perturb the classical contraction by $D_0-D_0|_{\hbar=0}$ using the geometric series of §11 on both sides, with the inclusion corrected by $(1+h_{\rm BRST}^{(0)}(D_0-D_0|_{\hbar=0}))^{-1}$. Here $h_{\rm BRST}^{(0)}$ is the classical relative homotopy. The transfer is zero since the perturbation raises ghost number and the retract has only ghost number zero. This constructs the quantum maps $\pi_{\rm BRST},\iota_{\rm BRST},h_{\rm BRST}$ onto $H^0(D_0)$. Now perturb by $\sum_{\substack{k\ge1\\\mathrm{rigid\ ghost\ powers}}}D_k$. A term with $r$ insertions and $r-1$ homotopies has shift

$$
\sum_{\substack{1\le j\le r\\\mathrm{insertions}}}(1-k_j)-(r-1)
 =1-\sum_{\substack{1\le j\le r\\\mathrm{insertions}}}k_j=0
 \quad\Longrightarrow\quad r=k_1=1.
$$

Negative shifts in the projection series terminate on bounded sectors. With superscripts in parentheses denoting loop orders this gives

$$
\begin{aligned}
[Q_\hbar]&=\pi_{\rm BRST}D_1\iota_{\rm BRST},\\
[Q_n]&=\sum_{\substack{i+j+k=n\\\mathrm{loop\ orders}}}
 \pi_{\rm BRST}^{(i)}D_1^{(j)}\iota_{\rm BRST}^{(k)},\\
\pi_{{\rm BRST},\infty}&=\pi_{\rm BRST}
 \left(1+\sum_{\substack{k\ge1\\\mathrm{rigid\ ghost\ powers}}}D_k h_{\rm BRST}\right)^{-1},&
\Pi_{\rm comp,\hbar}&=\pi_{{\rm BRST},\infty}\iota_{\infty,\hbar},\\
[Q_\hbar]\Pi_{\rm comp,\hbar}&=\Pi_{\rm comp,\hbar}s_\hbar^{\rm hol}.
\end{aligned}
$$

Thus the ordered formula gives the matrix on the labels of matched representatives. In a prescribed physical basis the exact recursion, with $s_j^{\rm hol}$ from §10, is

$$
 [Q_n]\Pi_{\rm comp}^{(0)}
 =\Pi_{\rm comp}^{(0)} s_n^{\rm hol}
 +\sum_{\substack{1\le j\le n\\\mathrm{matching\ orders}}}
 \left(\Pi_{\rm comp}^{(j)}s_{n-j}^{\rm hol}
 -[Q_{n-j}]\Pi_{\rm comp}^{(j)}\right).
$$

The use of a retraction on the full relative module in this calculation is conditional. For example in the absolute free Abelian complex the undifferentiated gauge ghost is closed and cannot be a boundary, since the linearized field variation only supplies its derivatives. A retraction of that complex onto ghost number zero would contradict this class. Also a specialization at $\xi^-=1$ alone cannot determine the coefficient at $\xi^-=0$ of a derivative in $\xi^-$. Sections 14 and 17 construct polynomial counterterms in the fixed-ghost equivalence class. Sections 15–16 use a retraction after the absolute comparison.

## 13. Starting with an independently restored action

There is a second direction of comparison that avoids extending the particular counterterms of §4. Take an independently restored BMHV Ward family and specialize it. Here take the massless marginal sector with cubic superpotentials, no dimensionful finite insertions, and the homogeneous gradings of [Paper III §2](../papers/III_twist_axiomatic/sections/s02_axioms.tex). Take the common classical $R$-charge $2/3$ for the chiral scalars. Use translation invariance, dotted rotation invariance and the two gradings left after fixing the supercharge. In terms of canonical dimension $\Delta_{\rm can}$, left spin weight $J_L$, ordinary ghost number $\mathrm{gh}$ and $R$-charge $R$, the three constraints on an action density are

$$
 \Delta_{\rm can}+\tfrac12\mathrm{gh}=4,\qquad
 J_L-\tfrac12\mathrm{gh}=0,\qquad
 \mathrm{tdeg}=\mathrm{gh}-R=0 .
$$

The chosen generator $Q_-$ raises canonical dimension by $1/2$, lowers $J_L$ by $1/2$ and lowers $R$ by one. Thus its three shifts equal those of the gauge differential. This is a condition on the grading of local terms, with no assumption of a conserved local $R$ current. For comparison use the continuation with lifted physical interaction vertices and the full free inverse. Between physical slots its hat-odd spinor numerators vanish, the remaining lines are homogeneous, and $P_d$ has the same grading as its physical restriction. Subtractions therefore preserve the gradings on the physical slots. One can see this directly in original coordinates before $T_{\rm lin}$, including the mixed ghost line of Stage 40. The generators of §4, the bracket and its contraction satisfy the same balances. For a different continuation the assumption is made on its renormalized family after the local change of prescription in §4.

Reverse §4 for this family. Suppose that through order $\hbar^{n-1}$ the result equals the starting action with the chosen formal couplings. At order $\hbar^n$ the difference $\delta S_n$ obeys

$$
0=[\hbar^n](D_{\rm loc}(\mathcal V')-D_{\rm loc}(\mathcal V))
 =\{S_{\rm tw,red}+S_{\mathcal T},\delta S_n\}.
$$

The same conclusion holds for a comparison modulo $\hbar^{n+1}$. The pair homotopy of §11 commutes with spacetime derivatives, so works modulo total derivatives. Remove the exact terms that contain a pair. The remaining integrated cohomology can be computed without assuming a form for the component coefficients.

Polarize a term of arity $N>0$. In momentum space impose momentum conservation by eliminating the final momentum. On the exterior component indices the free differential contracts with the $N$ antiholomorphic momenta. For each dotted direction the sum is zero. Change the exterior basis to the differences and the common direction. This gives the Koszul differential on the $2(N-1)$ independent antiholomorphic momentum components and zero on two exterior generators. More explicitly, if $e_i$ here labels the exterior slot on input $i$ and $p_{i,-\dot a}$ its derivative symbol in one direction, contraction sends $e_i$ to $p_{i,-\dot a}$ for $i<N$ and $\sum_{\substack{1\le i\le N\\\mathrm{slots}}} e_i$ to zero. Removing the independent pairs gives the superfield product in a common form variable at degree $j=0,1,2$ with only holomorphic derivatives. Symmetrizing back and taking compact-group invariants commute with this calculation by averaging.

Write $p_{\mathfrak c},p_{\mathfrak b},p_\gamma,p_\beta$ for the counts of the four species, $N$ for their sum and $d_+$ for the holomorphic derivative count. In degree zero of the exterior algebra their respective values are

$$
\begin{array}{c|rrrr}
 &\mathfrak c&\mathfrak b&\gamma&\beta\\\hline
\Delta_{\rm can}+\mathrm{gh}/2 &1/2&2&1&3/2\\
J_L-\mathrm{gh}/2 &-1/2&1&0&1/2\\
\mathrm{gh}-R &1&0&2/3&1/3
\end{array}
$$

Each form step adds $(1/2,0,-1)$, and each holomorphic derivative adds $(1,1/2,0)$. Substitution and subtraction of the spin equation from the dimension equation give

$$
2N+j+d_+=8,\qquad
p_{\mathfrak c}=2p_{\mathfrak b}+p_\beta+d_+,\qquad
3p_{\mathfrak c}+2p_\gamma+p_\beta=3j .
$$

Eliminating $p_{\mathfrak c}$ gives $3j=2N+d_+$, hence $j=2$ and $N+d_+/2=3$. The $d_+=2$ possibility has two ghosts and vanishes by integrating the antisymmetric pair of derivatives by parts. Larger $d_+$ is impossible. At $d_+=0$ the only possibilities are

$$
\mathfrak b\mathfrak c\mathfrak c,\qquad
\mathfrak c\gamma\beta,\qquad
\gamma^3 .
$$

This is a calculation of free **integrated cohomology**, so unequal component weights and kinetic corrections have been tested before taking the quotient. By increasing arity, subtract free primitives with the full differential. The new remainder begins one arity higher. For the three surviving cubic superfield terms the order-four obstruction is itself a derivative-free common top component. It can be free-exact only if its coefficient vanishes. This follows by setting all momenta to zero. Thus the cubic tensors satisfy precisely the linearizations of Jacobi, the representation identity and invariance of the potential.

For a compact semisimple gauge algebra with nonzero gauge coupling these give the following elimination. The bracket change is a Lie algebra two-cocycle with values in the adjoint module. The first and second Whitehead lemmas for finite-dimensional modules of a semisimple Lie algebra give

$$
 H^2(\mathfrak g,\mathfrak g)=0,\qquad
 H^1(\mathfrak g,\operatorname{End}\mathcal R)=0 .
$$

Thus changing the gauge basis removes the bracket change. With the bracket fixed, the representation change obeys the one-cocycle equation and is removed by a matter basis change. Equivalently these are the Hamiltonian changes generated by the integrated top components of $\mathfrak b_B\mu^B{}_A\mathfrak c^A$ and $\gamma_J m^J{}_I\beta^I$, with the dual basis changing contragrediently. For the adjoint two-cocycle one can also obtain the primitive by the usual Casimir contraction. To give the argument for both uses, take an orthonormal compact basis $e_i$ and the coefficient action $\rho$. For the Chevalley–Eilenberg cochain differential $d_{\rm CE}$ let $\iota_{e_i}$ insert $e_i$ in the first argument. On a cochain $\omega$ evaluated on arguments $X_1,\ldots,X_k$ one has

$$
\begin{aligned}
((d_{\rm CE}\iota_{e_i}+\iota_{e_i}d_{\rm CE})\omega)(X_1,\ldots,X_k)
 &=\rho(e_i)\omega(X_1,\ldots,X_k)\\
 &\quad-\sum_{\substack{1\le j\le k\\\mathrm{arguments}}}
    \omega(X_1,\ldots,[e_i,X_j],\ldots,X_k),\\
\left[d_{\rm CE},\sum_{\substack{i\\\mathrm{orthonormal\ basis}}}
 \rho(e_i)\iota_{e_i}\right]_+
 &=\sum_{\substack{i\\\mathrm{orthonormal\ basis}}}\rho(e_i)^2
\end{aligned}
$$

Here $[-,-]_+$ denotes the anticommutator. Indeed $[d_{\rm CE},\rho(e_i)]$ inserts $\rho([X_j,e_i])$ with the alternating argument sign. Its sum against $\iota_{e_i}$ cancels the argument terms by skewness of $\operatorname{ad}_{X_j}$. The negative of the last sum has quadratic form $\sum_{\substack{i\\\mathrm{orthonormal\ basis}}}\|\rho(e_i)v\|^2$ in an invariant inner product. Invert it off the invariant subspace. The adjoint has no invariant subspace here. A one-cocycle in the trivial summand of $\operatorname{End}\mathcal R$ vanishes on $[\mathfrak g,\mathfrak g]=\mathfrak g$. This proves the two needed vanishings.

The remaining cubic $P(\gamma)$ is invariant. A matter rotation commuting with the gauge action changes it at first order by $(m\gamma)_I\partial^I\bar W$ where $(m\gamma)_I=\gamma_J m^J{}_I$. Thus the first remaining discrepancy has exactly the freedom of an invariant antichiral cubic modulo these rotations. If $\delta S_n=s_0\Psi+\int\Omega\wedge[P(\gamma)]_{(0,2)}$, the order-$n$ flow of §4 with generator $-\hbar^n\Psi$ removes the first term and changing $\bar W$ to $\bar W+\hbar^nP$ supplies the second. This also works in the opposite direction, by adjusting the invariant finite antichiral counterterm. Repeat in $\hbar$. For perturbation at $g=0$ the basis argument dividing by $g$ applies only when the corresponding difference carries the necessary gauge coupling. The fixed-scheme proof of §§2–11 uses no division by $g$.

On a reductive algebra there are additional coefficients. With $\mathfrak a$ the centre, the same argument on the semisimple ideal leaves a bracket change $\Lambda^2\mathfrak a\to\mathfrak a$ and commuting-sector representation changes on the centre. For example a mixed bracket change with one central input is a derivation on the semisimple ideal and is removed by changing that central basis vector by an element of the ideal. Simultaneously diagonalize the unperturbed central action. On a block between distinct characters the central one-cocycle equation is the vanishing of the alternating product with the nonzero character difference, hence that block is a coboundary. On equal-character blocks the infinitesimal changes must still preserve the potential and satisfy the charge and anomaly conditions. These parameters have to be matched separately. A changed representation or changed cubic need not give the same $Q_n$ in the original letters. For matched formal data one substitutes them in §10, including its tree term, **before** extracting $[\hbar^n]$.

This proves bulk matching for an independently given homogeneous massless family with the indicated parameters fixed, using only the BMHV comparison. The absolute-to-relative source comparison is given in §§15–16. If a source basis is changed by $Z_\delta=1+\hbar\delta_1+\cdots$, the coefficient at first order changes by $s_0\delta_1-\delta_1s_0$. At general order it changes by the coefficient of $Z_\delta^{-1}s_\hbar Z_\delta-s_\hbar$. An unqualified equality of the matrix in every source basis is false.

## 14. Polynomial restoration for a semisimple gauge algebra

For the chosen chiral supersymmetry there is a way to obtain the variable-ghost action in §12. Take $\mathfrak g$ compact semisimple, $g\ne0$, and work at fixed coupling over the complex numbers, order by order in $\hbar$ in the perturbative vacuum. The Lie algebra contraction below can divide by $g$. This step makes no claim of analyticity at $g=0$. Allow the lower superpotential coefficients as formal insertions. A coefficient of a monomial of degree $j$ has dimension $3-j$ and $R$-charge $2(3-j)/3$ in $W$ and $-2(3-j)/3$ in $\bar W$. These spurion degrees preserve all three balances of §13. This argument constructs the Ward identity for $Q_-$ and gauge symmetry. It makes no extension to the other supersymmetries.

Use the original linear gauge with the full free BMHV quadratic action, and all interaction slots lifted by $\sharp$. The master vector field on physical vertices can be computed by §3 from this time-ordered exponential alone. At variable $\xi^-$ the only additional free covariance between lifted original fields on the gauge graph is the ghost–gaugino entry proportional to $\xi^-$ in Stage 40 §10. There is no inverse power of $\xi^-$. A physical propagator for a same-chirality spinor pair vanishes because its numerator is proportional to $u^{\mathsf T}\hat C\Gamma^m u$. All remaining physical numerators have the grading of their four-dimensional restrictions. In products of lifted slots the full free inverse is contracted between the two lifts on each line. Thus the physical expansions, their pole subtractions and the logarithm of the exponential respect the three balances. In particular they are polynomial in $\xi^-$ for polynomial input in a fixed bounded sector. Inverting the insertion map at successive interaction orders begins with the identity and preserves this property. This also proves polynomiality of the sourced master vector field in this prescription.

In the fixed-ghost action from §4, undo changes of continuation to use precisely this homogeneous prescription. The generator $\Psi_{\rm tw}$ and the generator of the triangular change have grading $(-1,-1/2,+1/2)$ in the order $(\mathrm{gh}-R,\Delta_{\rm can}+\mathrm{gh}/2-4,J_L-\mathrm{gh}/2)$. For example $f_{++}\lambda_-$ has dimension $7/2$, left weight $1/2$ and $R=1$. The bracket adds the opposite shifts to a generator acting on an action. The linear graph, the free Wick identity and the transported solution can therefore all be taken homogeneous. Terms with **positive** ordinary ghost number are the only ones requiring negative powers of $\xi^-$ to reconstruct a degree-zero action. We eliminate them.

Here are the local BRST cohomology facts used in the elimination. Write $D_0^{(0)}$ for the classical action differential at zero rigid ghost, including the equations of motion. Work first with unshifted antifields. Changing back to the linear gauge is a ghost-number-preserving canonical change. On the polynomial algebra of jets at a point,

$$
H^k(D_0^{(0)})=
H^k_{\rm CE}(\mathfrak g,\ \text{on-shell covariant jets}),\qquad
H^{k<0}(D_0^{(0)})=H^1(D_0^{(0)})=H^2(D_0^{(0)})=0 .
$$

Here $H_{\rm CE}$ denotes Lie algebra cohomology. For the last two vanishings one takes the union of finite-dimensional coefficient modules. The argument for the jet resolution is as follows.

1. Remove the nonminimal pair and its dual. Filter by antifield number, counting a gauge-ghost antifield twice. The part lowering this number takes field antifields to the Euler equations and the ghost antifield to the gauge Noether relation among them. For independent equations and jets this is a Koszul resolution. Explicit independent leading coordinates can be selected using direction $0$. The auxiliary equations solve for $D,F,\bar F$ and all their derivatives. The fermion equations solve for the first $0$ derivatives and their derivatives since the coefficient of $\partial_0$ is invertible. The scalar equations solve for the second $0$ derivatives and their derivatives. For the vector use the three spatial equations to solve for $\partial_0^2 V_i$, $i=1,2,3$, and their derivatives. In the remaining equation use only spatial derivatives of the Gauss equation. Its leading part is $\partial_1\partial_0 V_1+\partial_2\partial_0 V_2+\partial_3\partial_0 V_3-\sum_{\substack{i=1,2,3\\\mathrm{spatial\ directions}}}\partial_i^2 V_0$ up to an overall sign, with pivot $\partial_1\partial_0 V_1$. These pivots and their spatial prolongations are independent of the preceding ones. The time derivatives of the Gauss equation are eliminated by the divergence identity obtained by varying the action under a local gauge transformation. The coefficient of $\partial_0$ on that equation is the identity. The identical triangular replacement of the dependent antifield jets by the variations of the ghost-antifield jets pairs all relations. Nonlinear terms use lower differential order in the equations, or are eliminated using the preceding equations. This gives the contracting pairs by substitution, also order by order in lower-degree couplings.
2. The fully symmetrized derivatives of $V_\mu$ pair with the positive derivatives of the gauge ghost. Their leading variation is $-\partial_{\mu_1}\cdots\partial_{\mu_k}\mathfrak c$ for $k\ge1$. The other derivatives are curvature jets and covariant matter jets, subject to the Bianchi and on-shell relations. This follows successively by splitting off the fully symmetric derivative and replacing each antisymmetric difference by curvature, with a lower-order product of connections. In the absolute complex take the symmetrized connection jets and their actual BRST variations as pairs. For the relative calculation first separate the constant gauge rotation on the minimal coordinates. On generators other than the bare ghosts, subtract the terms with one undifferentiated ghost from the variation. The part left has square zero by taking the component with no bare ghost in $(D_0^{(0)})^2$. It commutes with constant rotations by equivariance. Pair the symmetric jets with these subtracted variations and restrict to invariants. The leading derivative of the ghost is unchanged. The remaining differential is the Lie algebra differential of the undifferentiated ghost on the covariant jets. $g\ne0$ identifies the rescaled infinitesimal action with that of $\mathfrak g$. The corresponding relative complex, taking constant invariants and omitting the undifferentiated ghost, has only ghost number zero in cohomology.
3. On coefficient modules with no trivial summand the Casimir contraction in §13 applies. In degree two with trivial coefficients an alternating cocycle defines a skew operator $A$ by the invariant nondegenerate form, $\omega(X,Y)=\kappa(AX,Y)$. The cocycle equation is $\kappa(A[X,Y]-[AX,Y]-[X,AY],Z)=0$. Thus $A$ is a derivation and is inner by the degree-one result on the adjoint. The cocycle is a coboundary. This proves the stated vanishings. Compact averaging preserves the contraction.

For an **integrated** density of positive ghost number $r$ the balances force $R=r$ and $\Delta_{\rm can}=4-r/2$. Suppose it is $D_0^{(0)}$-closed modulo a divergence. Descend by the horizontal exterior derivative on spacetime, replacing the divergence by its current, and repeat. At descent length $l$, the coefficient has ghost number $r+l$, form degree $4-l$, charge $R=r$ and dimension $4-r/2-l$. This uses the local algebraic Poincaré lemma on unconstrained jets. In this application it follows by polarizing a positive-arity polynomial, using independent momenta on its slots before integration by parts, and taking the four total momenta as the first four polynomial variables. Exterior multiplication by the total momentum has Koszul cohomology only in degree four. Field-independent constant forms have zero ordinary ghost number. This also allows lifting a trivial bottom through the descent by subtracting exact forms at each step.

A nontrivial bottom must have $r+l\ge3$ by the point calculation. All field and coupling coefficients satisfy $|R|\le 2\Delta_{\rm can}/3$, including antifields and the undifferentiated ghost. Hence

$$
r+l\ge3,\qquad r\le\tfrac23(4-r/2-l)
\quad\Longrightarrow\quad 2r+l\le4,\qquad (r,l)=(1,2).
$$

At this last possibility the coefficient has dimension $3/2$ and charge $1$. The only possible on-shell coefficient is a single left gaugino times ghost factors. It transforms in the adjoint, which has no invariant summand. The Casimir contraction removes its cohomology in degree three too. This proves vanishing of positive-ghost integrated BRST cohomology in the required balances. The argument constrains the **counterterm** density of weight four. It does not assert vanishing of the gauge anomaly complex.

Now induct on loop order. Suppose lower bulk vertices already have nonpositive ordinary ghost number. Their homogeneous continuation puts $(\xi^-)^{-k}$ on a term of ordinary ghost number $k\le0$. The breaking they generate at the next order has total ghost number one and is polynomial, hence has ordinary ghost number at most one. Write $r>0$ for the highest ordinary ghost number of that order's restoring counterterm $S_n$ in the fixed solution. Extracting ghost number $r+1$ of its master equation gives

$$
D_0^{(0)}(S_n)_{\mathrm{gh}=r}=0\quad\text{modulo total derivatives}.
$$

The vanishing just proved supplies an integrated primitive $\Psi$ of ghost number $r-1$. Use §4 with generator $-\hbar^n\Psi$. It subtracts $s_0\Psi$ at this order. Its highest component is precisely $(S_n)_{\mathrm{gh}=r}$ and the $Q_-$ part has ghost number $r-1$. Repeat down to zero. A primitive can be chosen in the homogeneous sector by projecting onto the required weights. Higher orders of the same flow retain a fixed-ghost solution, so the induction continues. The argument uses only a finite upper ghost bound per order, which follows from $\Delta_{\rm can}+\mathrm{gh}/2=4$ and nonnegative field dimensions.

After inserting the powers $(\xi^-)^{-k}$ into the resulting vertices, the master equation of ordinary ghost number $j$ carries the single power $(\xi^-)^{1-j}$. Its value at one is zero, hence the polynomial vanishes. With a source the same construction of §3 now gives $\mathbf D(\xi^-)$ of §12. Switching back to the full interaction vertices of Stage 40 uses §4 at **variable** ghost. Both time-ordered expansions have polynomial coefficients and their tree inverse is constructed in interaction order. Thus neither the scheme map nor its inverse introduces negative powers. This supplies a polynomial representative in the matched fixed-ghost equivalence class. It does not assert that the particular intermediate counterterms of the path were polynomial.

## 15. A projection that removes the undifferentiated ghost

We next remove the assumption that the comparison itself respects the relative subspace. Work on the holomorphic jets, first including the undifferentiated ghost. Let $A$ be a nonzero top exterior product of the undifferentiated ghosts in a chosen ordered basis of the gauge algebra. Its parity is $\dim\mathfrak g$ modulo two. Write $[A]$ for extraction of this coefficient with all undifferentiated ghosts on the left. The normalization cancels between $A$ and $[A]$. Denote projection onto constant gauge invariants by $\operatorname{Av}_G$ (Haar average of total mass one).

Let $s_\hbar^{\rm rel}$ denote the restriction of §10 to the invariant bottom jets without undifferentiated ghosts. Then

$$
\operatorname{Av}_G[A]\,s_\hbar^{\rm hol}
 =(-1)^{|A|} s_\hbar^{\rm rel}\operatorname{Av}_G[A].
$$

Indeed at tree order the part increasing the undifferentiated ghost count by one is the Chevalley–Eilenberg differential. Its scalar part from degree $\dim\mathfrak g-1$ to the top is proportional to the trace of an adjoint generator and vanishes by unimodularity. On the coefficients the infinitesimal gauge action vanishes after averaging. At positive orders every new ghost from §10 is differentiated. A term hitting an undifferentiated ghost can never reach top degree. All terms leaving the top product as spectator move the odd operator past $A$, giving the displayed sign.

Ordinary multiplication by $A$ need not commute with the quantum differential. We construct a corrected multiplication, using the marked insertion of [Paper III, supplementary ring calculation](../papers/III_twist/supp_ring.tex) in the BMHV algebra of §3. Take one neutral chiral multiplet with no superpotential or gauge coupling. Its retained superfields are $\gamma_{\rm aux},\beta_{\rm aux}$ from the same free inverse. Add a square-zero coefficient $\eta$ of parity $|A|$ on the left and the single integrated vertex

$$
 -\eta\int\Omega\wedge[A(\mathfrak c)\gamma_{\rm aux}]_{(0,2)} .
$$

Here $A(\mathfrak c)$ replaces the bottom ghost by the full superfield. Its gauge variation has too many odd ghost factors and its linear variation is a total derivative after form integration. It therefore solves the classical equation to order $\eta$. In a bulk graph containing this vertex there are at most $v-1$ outgoing lines, so every connected such graph is a tree. Pure bulk subgraphs have already been handled in §7. The uncut rank proof of §6 is independent of valence. It also applies with one marked vertex and one bottom source. The local degree proof there shows that new source terms still have only bottom holomorphic jets as outputs. It requires no classification of the marked graphs by shape. Thus the deformed source differential squares to zero on these jets by §3. The coefficient $\eta$ is an insertion parameter and introduces no regulator.

For a bottom polynomial $X$ without auxiliary variables let $A\star X$ be the coefficient of $\eta$ in the deformed differential of $\beta^{(0)}_{\rm aux} X$, evaluated at zero auxiliary variables. At tree level the bracket of the displayed vertex with $\beta_{\rm aux}^{(0)}$ gives $\eta A$. At $\eta=0$ the auxiliary variables decouple and the variation of $\beta_{\rm aux}^{(0)}X$ is $-\beta_{\rm aux}^{(0)}s_\hbar^{\rm hol}X$. Taking the auxiliary-free coefficient of $\eta$ in the square gives

$$
 A\star X\big|_{\hbar=0}=AX,\qquad
 (-1)^{|A|}s_\hbar^{\rm hol}(A\star X)-A\star(s_\hbar^{\rm hol}X)=0 .
$$

Combining the two identities constructs a chain map to the relative complex,

$$
 X\longmapsto\operatorname{Av}_G[A](A\star X).
$$

Its tree value is precisely the average of the component with zero undifferentiated ghosts. Its restriction to the relative complex is the identity at order zero and has a formal inverse there. Postcompose with that inverse to obtain a chain retraction. This avoids dropping a ghost before evaluating a quantum cut. For example a cut on $\mathfrak c^A\tilde f_{++B}$ can consume the undifferentiated ghost, so simple evaluation at $\mathfrak c=0$ would fail the chain-map test. For a disconnected compact group the two occurrences of the volume line carry inverse determinant characters, which cancel.

## 16. From physical BRST classes to the relative fan

Use the family constructed in §14, or any polynomial family matched by §13. For the following construction the required point conditions are vanishing of the classical negative-ghost cohomology and a flat lift of the classical ghost-zero cohomology to $H^0(D_0)$. For semisimple $\mathfrak g$ they follow from §14. In detail, the first uncorrected coefficient of the variation of a ghost-zero lift is closed of ghost number one by $D_0^2=0$. Subtract a primitive at that loop order. A relation divisible by $\hbar$ can be divided by $\hbar$ in cohomology because a closed leading primitive of degree $-1$ is exact. This proves existence and absence of torsion, order by order. On a bounded sector all linear splittings can be made on finite jet spaces.

Use the subcomplex with all negative ghost numbers, $\ker D_0$ at ghost number zero and nothing in positive ghost number. It embeds in the absolute fixed-ghost complex. Indeed $D_1$ takes $\ker D_0$ to itself, $D_0$ takes degree $-1$ into $\ker D_0$, and every $D_k$ with $k\ge2$ lowers ghost number. Denote this truncation by $\tau_{\le0}$. Its projection to the ghost-zero class intertwines $\mathbf D(1)$ with $[Q_\hbar]$. The kernel contracts first for $D_0$ by the preceding point conditions, and then for $\mathbf D(1)$ by the series in §12. Each extra homotopy lowers ghost number. Boundedness follows for instance at fixed $\Delta_{\rm can}+J_L$ in the physical jet filtration, with formal coupling coefficients kept in their assigned weights. Thus there is a chain inclusion

$$
\iota_{{\rm BRST},\infty}=
 \left(1+h_{\rm BRST}\sum_{\substack{k\ge1\\\mathrm{rigid\ ghost\ powers}}}D_k\right)^{-1}
 \iota_{\rm BRST}:
 (H^0(D_0),[Q_\hbar])\longrightarrow(\tau_{\le0},\mathbf D(1)).
$$

This argument does not contract away the positive cohomology of the absolute complex. Compose with the embedding, the absolute comparison $\mathcal T_{\rm twist,\hbar}$ of §11 and the retraction of §15. The result is a chain map from physical classes to the relative fan. It uses no assumption about undifferentiated ghosts in the loop corrections to the absolute comparison.

**Tree check.** In the unshifted minimal variables let the classical relative subcomplex consist of constant-gauge invariants with no undifferentiated gauge ghost. The nonminimal sector can be removed first by the pair contraction. Its minimal inclusion is carried back by the usual gauge shift. There are two maps from the classical relative subcomplex:

1. Include into the absolute complex and take $\pi_\infty$. The result already lies in the relative holomorphic subspace. The four bare-ghost corrections in the substitutions of Stage 40 §5 contain respectively $V_+,\lambda_+,\phi,\psi_+$, all discarded. Differentiating the triangular generator with respect to any one of these fields leaves the corresponding dual partner $\bar\lambda^\ddagger,D^\ddagger,\psi^{\ddagger-},F^\ddagger$, also discarded. Its ghost derivative contains no bare ghost. The shear $\Psi_{\rm tw}$ contains no ghost. Its only translated field is $D$ in $-D^A\lambda_{+A}/2$. After the $\lambda_+$ derivative the bare-ghost correction from $D$ still contains the discarded $\lambda_+$. The discarded ideal is closed under spacetime derivatives. At free order the only ghost dependence of the triangular change is through derivatives of the ghost. The pair contraction and the two-symbol Koszul contraction of §11 work on the relative complex. They can be averaged over the compact group. At nonzero coupling the tree projection stays a quasi-isomorphism by filtering by field number, since the terms from cubic vertices raise field number. Treat mass and linear vertices formally. Equivalently, contract the mapping cone starting from the free inverse by the same geometric series. The field filtration on point jets terminates at fixed homogeneous weight, or one works in its formal completion.
2. Truncate the classical relative subcomplex at zero as above. Its inclusion into the untruncated relative subcomplex is a quasi-isomorphism for the total differential. Indeed the quotient is acyclic for $D_0^{(0)}$ by step 2 of §14. Perturb by $Q_-$, whose product with the contraction lowers ghost number. The map from the truncated relative subcomplex to the truncated absolute one is also a quasi-isomorphism. For $D_0^{(0)}$ both have the same on-shell invariant jet cohomology in degree zero and zero negative cohomology. The same lowering argument applies to their mapping cone, using the shifted degree on the cone.

The resulting diagram commutes since the tree map of §15 is the identity on relative outputs. This proves that the map from physical classes to the relative fan is a quasi-isomorphism modulo $\hbar$. Subtracting primitives on its cone loop by loop proves the quantum quasi-isomorphism.

**Matched representatives.** For clarity, the reverse chain map can be constructed without assuming that an absolute inverse lands in $\tau_{\le0}$. At tree level include the relative holomorphic jets into the original total relative complex by $T^{-1}$. The three completed letters and the derivatives of $\mathfrak c$ are independent of the undifferentiated ghost. Eliminate the gauge jets first. For the totally symmetric plus jets the equation of the corresponding pair is the derivative of

$$
s_0V_{+\dot a}{}^A=-(\nabla_{+\dot a}\mathfrak c)^A-2\bar\lambda_{\dot a}{}^A .
$$

Set the symmetric pure gauge jets and their partners to zero. Along any fixed dotted polarization the connection and all its symmetric derivatives then vanish at the point. Repeated differentiation of the last equation gives the replacement of §12. Polarizing back gives the symmetrized covariant expression. The analogous substitutions for all connection jets are triangular in the highest ghost derivative. In the minimal action the field variations are antifield-independent. After this substitution all remaining ghost degrees are nonpositive. Passing to the degree-zero quotient by the Euler equations sets the antifield terms of the completed letters to zero. This yields the tree cochain map $\Pi_{\rm comp}^{(0)}$ of §12. More precisely, before taking invariants subtract the constant rotation as in §14 from the total variation of every symmetric connection jet. The subtracted total differential still squares to zero, since $Q_-\mathfrak c=0$. Use its actual images as the second coordinates of the pairs. The ideal they generate together with the first coordinates is differential. The free linear pairs split, and their ideal contracts by the pair count. Indeed on the remaining linear coordinates any component into a pair can be removed by the pair homotopy. At positive field order use the geometric series on that ideal. On the quotient there is no positive ghost variable. Its degree-zero projection sets antifields to zero modulo the resulting Euler equations. On the relative truncation this map equals the ordinary projection to physical classes. Negative ghost degree forces an antifield and kills the image. A ghost-zero BRST cycle differs from an invariant on-shell representative by the BRST variation of a negative-degree element. Its total variation projects to zero, and the extra $Q_-$ variation still contains an antifield. On a covariant representative the remaining substitution just chooses the symmetric connection jets zero, leaving the invariant polynomial in curvature and covariant jets. This proves equality on the truncation itself.

The tree map is injective on the polynomial algebra of independent on-shell letters (with the representation's polynomial identities understood). For the free symbol, symmetrized plus derivatives of the scalar, left matter fermion, left self-dual curvature and right gaugino have all their left indices highest and all their dotted indices symmetric. Traces, the contracted Weyl symbols and the divergence or Bianchi symbols remove only contracted components. More explicitly their evaluations on rank-one null momenta $p_{a\dot a}=\lambda_a\bar\lambda_{\dot a}$ have spinor factors $1,\lambda_a,\lambda_a\lambda_b,\bar\lambda_{\dot a}$, respectively, where $\lambda,\bar\lambda$ in this test are independent commuting spinors parametrizing the momentum. The resulting homogeneous monomials span each symmetric dotted power as the right spinor varies. Independent field species and derivative degrees separate by polarization and momentum scaling. The on-shell jet algebra is freely generated on independent linear jet coordinates with graded commutativity by the triangular elimination of §14. Nonlinear terms preserve independence by the leading field filtration. The tree map is a quasi-isomorphism by the two comparisons above, since the relative holomorphic inclusion splits the tree projection.

Choose a tree chain retraction onto this image by splitting the acyclic quotient into pairs. At zero lower superpotential couplings this is linear algebra over the complex numbers. Lift first members of the pairs and their images under the full differential together with the displayed tree inclusion. The constant term of this basis change is invertible, so it works also over the formal lower couplings. The retraction is homotopic to the forward tree comparison. Indeed the inclusion of the relative truncation into the full relative complex and its inclusion into the absolute truncation have contractible cones by step 2. They can therefore be inverted up to homotopy. The projection to physical classes agrees on the relative truncation by the preceding gauge-jet calculation. Composing in either order now cancels these two inverses and leaves the relative holomorphic inclusion followed by $\pi_\infty$, or the corresponding projection followed by its inclusion. The first composite is the identity and the second is homotopic to the identity by the relative contraction. Any two homotopy inverses are homotopic by inserting these composites. Add the resulting homotopy commutator, with the **quantum** differentials, to the forward comparison. Denote this adjusted comparison by $\Pi_{\rm phys,\hbar}$. Its leading term is now the chosen retraction.

For the physical tree contraction write $h$ for the odd homotopy, with $h\Pi_{\rm comp}^{(0)}=0$. Denote the homological perturbation lift by the superscript HPL. Use the two geometric inverses

$$
\begin{aligned}
\iota^{\rm HPL}_{\infty,\hbar}
 &=\big(1+h([Q_\hbar]-[Q_0])\big)^{-1}\Pi_{\rm comp}^{(0)},\\
\Pi_{\rm comp,\hbar}
 &=\iota^{\rm HPL}_{\infty,\hbar}
       \big(\Pi_{\rm phys,\hbar}\iota^{\rm HPL}_{\infty,\hbar}\big)^{-1}.
\end{aligned}
$$

Identify the physical module with its flat lift using the BRST splitting. The first map intertwines the transferred differential with $[Q_\hbar]$ by the contraction calculation of §11 with both projection and inclusion corrected. The factor in parentheses on the second line is a chain map from that transfer to $s_\hbar^{\rm rel}$ and has constant coefficient one. Hence

$$
\boxed{\begin{aligned}
\Pi_{\rm phys,\hbar}\Pi_{\rm comp,\hbar}&=1,\\
[Q_\hbar]\Pi_{\rm comp,\hbar}
 &=\Pi_{\rm comp,\hbar}s_\hbar^{\rm rel},\\
\Pi_{\rm phys,\hbar}[Q_\hbar]\Pi_{\rm comp,\hbar}
 &=s_\hbar^{\rm rel}.
\end{aligned}}
$$

This proves the physical coefficient recursion of §12 without the relative-preservation assumption on the absolute comparison. In the matched basis the right side is §10 with the substitutions of §12 at every loop order. The inverses in this last construction prove existence of the invariant representative subcomplex. To evaluate the matrix **on its labels** only the tensors and moments of §10 are needed. Recovering a prescribed source basis uses the finite matching terms in §12.

For an interacting centre, the absolute positive-ghost vanishings of §14 need not hold. Sections 17–18 supply the polynomial family and flat ghost-zero lift in that case. Entirely decoupled central multiplets also follow by the free contraction and tensor product.

## 17. Constant shifts of central ghosts

Let the Lie algebra be compact reductive with centre $\mathfrak a$. The central charges and couplings are those of the initial action. Work in the homogeneous prescription of §14 before changing the continuation. On integrated functionals let $i_z$ differentiate from the left along a constant shift of the central ghost in direction $z\in\mathfrak a$. It acts on the undifferentiated ghost only. In this section $H_z=i_z S_{\rm cl}$ generates the constant matter rotation, $R_z=\{H_z,-\}$. It is transported by $T_{\rm lin}$ in the transformed coordinates. The free action has vanishing shift and $QH_z=0$. In the original variables $H_z$ is linear in the matter antifields, with field coefficients $-igz^At_A$ acting on chiral fields and $+igz^At_A$ acting from the right on antichiral fields. The free action on the projected slots and the covariance between them are equivariant. The dimensionally continued Majorana action on the complement need not have that property.

For an even interaction $\mathcal V$, the following identities include all spectator sources in the algebra of lifted physical slots:

$$
\begin{aligned}
 i_zD_{\rm loc}(\mathcal V)&=-dD_{{\rm loc},\mathcal V}(i_z\mathcal V),\\
 dD_{{\rm loc},\mathcal V}(H_z)&=-R_z\mathcal V .
\end{aligned}
$$

For the first, constant shift commutes with the contractions and differentiates each forest vertex by the same rule. Thus $i_z\mathcal Z=d\mathcal Z(i_z\mathcal V)$. Use $i_z Q+Q i_z=0$ and §3. To verify the second, for a quadratic insertion $K$ write $B_K$ for multiplication by $K$ conjugated by the free Wick operator. Before taking a limit this is

$$
 B_K=K+\hbar[\partial_{P_d},K]
       +\tfrac12\hbar^2[\partial_{P_d},[\partial_{P_d},K]] .
$$

For $H_z$ the last term vanishes. On the original linear gauge graph its matter antifield has zero contraction with everything. The same holds after linear transport. A connected diagram attached to $H_z$ through one line has that line's momentum fixed by the external argument on $H_z$. It has no new ultraviolet subtraction at $H_z$. More precisely subtract the part without this terminal vertex first. The remaining factor is multiplication or a first derivative of a regular amplitude times one fixed line. Hence $-\hbar\,d\mathcal Z(H_z)=B_{H_z}\mathcal Z$, with only the **external** line in $B_{H_z}$ now evaluated in four dimensions. In particular $[\partial_{P_4},Q]=\Delta_{\rm BV}$ there by §3. With $K$ quadratic the commutator on these external operations is

$$
 [Q,B_K]=B_{QK}-\hbar B_{[\Delta_{\rm BV},K]} .
$$

Here $B$ on an operator means the same conjugation. The identity follows by conjugating $Q$ back to $Q-\hbar\Delta_{\rm BV}$. For odd $H_z$, $[\Delta_{\rm BV},H_z]=-R_z$ and $R_z$ commutes with Wick contraction. Thus $[Q,B_{H_z}]=\hbar R_z$. Apply this identity to $\mathcal Z$, differentiate §3 along $H_z$ and use $R_z\mathcal Z=d\mathcal Z(R_z\mathcal V)$. The second variations cancel and injectivity proves the second identity. This use of $P_4$ evaluates a finite external tree, with no four-dimensional loop prescription.

To impose $i_z\mathcal V=H_z$ at the original end, polarize in an even constant central argument $w$ of ghost number two, dimension, spin and $R$-charge zero. It records the shift equation. Replace the vector field of §4 temporarily by

$$
 D_{\rm loc}(\mathcal V)+i_w\mathcal V-H_w .
$$

It squares to $R_w\mathcal V$ by the two identities, $i_w^2=0$ and $i_w H_w=0$. It is therefore square zero on invariant actions and has the same tangent flow there, with the extra term $i_w\Psi_t$. Use the invariant generators of §4. Set $w=0$ to recover the original transport.

**Initial condition.** The shift of $I_{\rm hol}$ generates the rotation of the retained matter slots alone. Call it $H_{w,\rm red}$. The missing rotation is the free differential of the following part of the triangular generator, evaluated on a constant ghost:

$$
\begin{aligned}
 \chi_w&=\frac g{\sqrt2}\int d^4x\, w^A(t_A)^I{}_J
   (\phi^J\psi^{\ddagger-}{}_I-\psi_+{}^J F^\ddagger_I),\\
 Q\chi_w&=-ig\int d^4x\,w^A(t_A)^I{}_J
 \left(\phi^J\phi^\ddagger_I+\psi'_-{}^J\psi^{\ddagger-}{}_I
            +\psi_+{}^J\psi^{\ddagger+}{}_I+F'^J F^\ddagger_I\right)
 =H_w-H_{w,\rm red}.
\end{aligned}
$$

Use the linear pair coordinates here. Indeed $Q\psi^{\ddagger-}=-i\sqrt2\,\phi^\ddagger$ and $Q F^\ddagger=-i\sqrt2\,\psi^{\ddagger+}$. The charge generator splits since the linear shear is invariant and the pair coordinates and retained coordinates are separately invariant subspaces for the rotation.

The exact initial solution is $I_{\rm hol}+\chi_w$. To check this beyond tree order note first that $\psi^{\ddagger-},F^\ddagger$ vanish on the linear graph, by Stage 40 §3. Each $\chi_w$ has at most one Wick line and two such vertices cannot pair, since $\phi,\psi_+$ have zero mutual and self covariances. Thus

$$
 \mathcal Z(I_{\rm hol}+\chi_w)=e^{-B_{\chi_w}/\hbar}\mathcal Z(I_{\rm hol}).
$$

Only fixed external momenta occur in this exponential of operators. The Hamiltonian derivation $\{\chi_w,-\}$ annihilates $\mathcal Z(I_{\rm hol})$ and commutes with $B_{\chi_w}$. In fact the former differentiates the four complementary pair coordinates and the latter has derivatives along covariances of $\phi,\psi_+$, which annihilate the coefficients of this derivation. In the commutator formula use $[\Delta_{\rm BV},\chi_w]=\{\chi_w,-\}$. Conjugation on the derivation in this formula might introduce a contraction. It vanishes **on functions of the retained variables**: the commutator $[\partial_{P_4},\{\chi_w,-\}]$ has at least one derivative on a complementary pair variable. Equivalently $\partial_{P_4}$ preserves the retained algebra, where the derivation is zero.

For $H_{w,\rm red}$ the two-contraction term of $B$ vanishes on the retained algebra already at finite $d$. The two lines at this integrated vertex have momenta $q,-q$. To saturate its form integral both ordinary numerators must use the form at this vertex, giving $k_{+\dot a}k_+{}^{\dot a}=0$. The one-line term has fixed momentum. Consequently

$$
\begin{aligned}
 -\hbar\, i_w\mathcal Z(I_{\rm hol})
   &= B_{H_{w,\rm red}}\mathcal Z(I_{\rm hol}),\\
 [Q,B_{\chi_w}]\mathcal Z(I_{\rm hol})
   &= (B_{H_w}-B_{H_{w,\rm red}})\mathcal Z(I_{\rm hol}).
\end{aligned}
$$

All these conjugated multiplication operators commute with the even $B_{\chi_w}$. The conjugated derivation commutes as well since $\{\chi_w,\chi_w\}=0$. The identities can be checked in the algebra of multiplication and differentiation before acting on a graph. The only two-line term needed on the retained exponential has just been evaluated at finite $d$. Also $[i_w,B_{\chi_w}]=0$. Using §7, this gives

$$
 (Q+i_w)\mathcal Z(I_{\rm hol}+\chi_w)
 =-\hbar^{-1} B_{H_w}\mathcal Z(I_{\rm hol}+\chi_w).
$$

By injectivity this is precisely the modified equation. No independent cancellation of a gauge anomaly is assumed in this step.

**Return to the original coordinates.** Apply §4 to the modified equation. The field content gives the useful bound

$$
 2(J_L-\mathrm{gh}/2)\le\Delta_{\rm can}+\mathrm{gh}/2
$$

on every field, antifield, derivative and coupling in the table of Paper III §2 at $r_I=2/3$. For instance the largest left weight of a dual fermion is $1/2$ with ghost number $-1$ and dimension $5/2$. The inequality is additive. In a homogeneous action the coefficient of $w^k$ has left balance $J_L-\mathrm{gh}/2=k$ and dimension balance $4-k$. Thus $2k\le4-k$ and only $k=0,1$ occur. The coefficient of $w$ cannot contain an undifferentiated ghost. Removing such a ghost would require $2(1+1/2)\le 3-1/2$.

At the tree endpoint the $w$ term vanishes. In the path generator only the matter part of the nonlinear triangular change contributes a central shift, giving $i_w\Psi_t=-\chi_w$. The nonlinear shear has no ghost and is independent of the four translated fields. The triangular changes commute with $\chi_w$ and with this shear. Thus the classical solution has term $(1-t)\chi_w$ throughout. Undo $T_{\rm lin}$, which commutes with constant central shifts. If a term linear in $w$ first reappears at loop order $n$, take its local density and replace its leftmost $w^A$ by $-\mathfrak c^A$ in the central slot. Use this odd density integrated with coefficient $\hbar^n$ as generator. Its shift cancels that entire term at order $n$, since no other undifferentiated ghost occurs. No choice of density modulo divergences changes the required integrated cancellation. The dimension and spin bounds exclude higher powers of $w$. Iterate. The solution is now independent of $w$, so the two coefficients of the equation give

$$
 D_{\rm loc}(\mathcal V)=0,\qquad i_z\mathcal V=H_z\quad(z\in\mathfrak a).
$$

These additional changes at $w=0$ are precisely local flows of §4 with identity classical part. Their tangent maps must be included in the comparison.

## 18. Descent and the physical charge with charged matter

In the prescription of §17, the positive loop vertices are shift invariant as integrated functionals. One can take densities independent of the undifferentiated central ghosts. In fact, the variational derivative with respect to any other field or antifield has zero constant shift since this derivative graded commutes with the shift. Scale all these other variables by a common parameter from zero to one and integrate the derivative in that parameter by parts in spacetime. This expresses the difference from the pure central ghost term as fields times those variational derivatives. A pure central ghost term of positive ghost number $r$ would need spurions of charge $r$ and dimension at least $3r/2$. Their charges are multiples of $2/3$, so $r\ge2$ is even. At $r=2$ the dimension budget is exhausted, leaving no spin to supply $J_L=1$. At $r>2$ the dimension budget is exceeded. A constant density is immaterial.

For the elimination in §14 use the complex of central invariants independent of the undifferentiated central ghosts. Take the invariant part by averaging. On point jets the classical differential preserves this complex since the anticommutator with $i_z$ is $R_z$. In step 2 of §14 the central symmetric connection jets still pair with all positive central ghost derivatives. The remaining Lie cohomology is that of the semisimple ideal with coefficients in the central-invariant on-shell jets. Hence the same negative, first and second cohomologies vanish in this complex.

For clarity, the descent in this smaller algebra requires two checks.

1. In a polarized density with some slot other than a central ghost, change that momentum to the total momentum. Positive powers on the differentiated central ghosts are unaffected. Thus the horizontal Koszul argument of §14 remains valid, including for a top density integrating to zero. A term containing only central ghost derivatives at descent length $l$ would need at least $r+l$ derivatives and spurion charge $r$. For odd $r$ the charge is impossible. For even $r>0$ already $r+l+3r/2>4-r/2-l$. There is therefore no missing constant or pure ghost class in that argument. The same reasoning applies to a divergence relation beginning the descent, whose ghost number is $r+1$.
2. The only remaining possible bottom, $(r,l)=(1,2)$, has a coefficient linear in a **central** left gaugino. Its other factor is a degree-three cohomology class of the semisimple ideal with trivial coefficients. To lift this bottom one step, its exterior derivative must have zero class at the point. On the constant coefficient ghost cocycle the derivative produces positive ghost derivatives, trivial in the point cohomology. More explicitly their primitive is the connection times the derivative of the cocycle in the ghost, by $D_0^{(0)} V_\mu=-\nabla_\mu\mathfrak c$ and the cocycle identity. The central gaugino is invariant. Therefore the remaining test is precisely closedness of the gaugino two-form on shell.

A dotted-rotation-invariant two-form linear in the left gaugino has only a self-dual slot $K_{ab}$, symmetric in $a,b$. Closedness is $\partial^{a\dot a}K_{ab}=0$ since the Hodge dual is a scalar multiple of the form. Test its free leading symbol on $p_{a\dot a}=\lambda_a\bar\lambda_{\dot a}$ and gaugino polarization $\lambda_a$, with the commuting spinors of §16. The equation is

$$
 \lambda^a K_{ab}(\lambda)=0\qquad\text{for all }\lambda .
$$

For $\lambda_+=x,\ \lambda_-=y$ this gives $yK_{++}=xK_{+-}$ and $yK_{+-}=xK_{--}$. The entries are linear polynomials. The first equation forces $K_{++}=c x,\ K_{+-}=c y$ for a scalar $c$. The second forces $c y^2=xK_{--}$, hence $c=0$ and $K_{--}=0$. This holds separately for each independent central gaugino and each independent cohomology class. The linear symbol suffices because the central gaugino equation has only nonlinear interaction corrections. A nonzero bottom cannot lift.

This proves the positive-ghost integrated vanishing needed in §14 with primitives independent of the undifferentiated central ghosts. Use their flows in the modified equation. Their $i_w$ terms vanish, so the central shift identity persists. Regrade by $\xi^-$ as in §14. $H_z$ has ordinary ghost number $-1$ and derives from an action term of ghost number zero. The shift equation persists for every $\xi^-$. Differentiating the two identities at the start of §17 at this solution gives

$$
 i_z\mathbf D(\xi^-)+\mathbf D(\xi^-)i_z=R_z,\qquad
 i_z D_0+D_0 i_z=R_z .
$$

In particular a central-invariant classical physical operator without bare ghosts lifts at ghost zero by solving in this smaller **point** complex. Its degree-one obstruction there vanishes. Every classical physical class has such a representative by the jet resolution of §14. Absence of negative cohomology in the absolute complex proves flatness as in §16. The change back to the full BMHV interaction transfers the conclusion by its polynomial tangent map, using the constant term at $\xi^-=0$ for the BRST comparison. This supplies both conditions of §16 for interacting central factors with the specified charges and cubic trace cancellation. No rigidity of Abelian charges under arbitrary finite changes of the action is used. At the isolated value $g=0$ the gauge differential is Abelian on all vector slots and the matter action is gauge decoupled. Use the same shift argument with all gauge directions central and $H_z=0$. If one also requires invariance under the original compact global group, average the splittings over that group. This separate specialization does not require dividing by $g$.

## 19. All physical coefficients and all jet moments

On the classical physical space $H^0(D_0^{(0)})$ choose complementary pairs $Y,[Q_0]Y$ to the image of $\Pi_{\rm comp}^{(0)}$ using the splitting in §16. Precisely, split the kernel of the chosen retraction into cycles and a linear complement $Y$ to the cycles. Acyclicity makes $[Q_0]$ on this complement a bijection onto the cycles. For formal lower superpotential couplings choose the pairs at their zero value first and lift the second members by the full tree differential. The resulting basis change is invertible by its constant term. Use the flat lift of §16 to view a chosen $y\in Y$ as a physical vector at every order.

Define the change of physical representatives $U_\hbar$ on this direct sum by

$$
\begin{aligned}
 U_\hbar\Pi_{\rm comp}^{(0)}X&=\Pi_{\rm comp,\hbar}X,\\
 U_\hbar y&=y,\qquad
 U_\hbar[Q_0]y=[Q_\hbar]y .
\end{aligned}
$$

Here $X$ runs over the relative holomorphic words. The map is the identity at tree order. Since $[Q_\hbar]^2=0$, §16 gives, with the first block expressed on the labels $X$,

$$
\boxed{
 U_\hbar^{-1}[Q_\hbar]U_\hbar
 =
 \begin{pmatrix}
 s_\hbar^{\rm rel}&0&0\\
 0&0&0\\
 0&1&0
 \end{pmatrix}_{\!\!(X,Y,[Q_0]Y)} .
}
$$

Thus at each $n\ge1$ the first block is the restriction of §10 and the two complementary columns vanish. The pair change is a choice of composite representatives. It is triangular in the loop order and finite at each fixed jet weight. If the original representatives are prescribed, write $U_i=[\hbar^i]U_\hbar$ and let $B_i$ denote the coefficient on the right of the boxed equation. Multiplying out gives

$$
 [Q_n]=B_n+
 \sum_{\substack{1\le i\le n\\\mathrm{matching\ orders}}}
 (U_i B_{n-i}-[Q_{n-i}]U_i).
$$

The pair columns of $U_n$ themselves use the physical Ward insertion. Thus this last equation is a conversion identity. A direct calculation in a prescribed basis starts with §3, using the finite map of §4 and the coefficient of $\xi^-$ on the lifts of §16. No unknown physical matching coefficient enters the **matched** matrix.

The comparison is with the supercharge of [Paper I, Definition of the quantum supercharge](../papers/I_dr_axiomatic/sections/s03_definitions.tex). For the corresponding single-current normalization one can also localize that same insertion. At $\xi^-=0$ move the term linear in $\xi^-$ in the free action into the insertion along with the interaction variation. Differentiating the free inverse gives $-P_d(\partial_{\xi^-}P_d^{-1})P_d$ on the gauge graph, exactly the two contractions of the differentiated quadratic vertex. Include its one- and zero-contraction terms on external backgrounds. Hence the constant insertion agrees with the original derivative, with the same source counterterms.

Replace its constant coefficient by a commuting test function $\zeta(x)$ and allow the local mixed current and composite-source insertions of the sourced action principle. At zero composite source the resulting local master insertion vanishes at $\zeta=1$. At first source order subtract the local constant-parameter action $D_1$ on the source and the variation of its lift by $D_0$. The residual again vanishes at $\zeta=1$ by differentiation of the constant Ward identity. To check the divergence primitive, polarize its other fields and sources. If $p$ is the momentum of $\zeta$, eliminate one other momentum by conservation, and denote the residual polynomial by $A(p)$. At each order, after the lower subtractions,

$$
 A(0)=0,\qquad
 A(p)=p_\mu\int_0^1
       \left.\frac{\partial A(k)}{\partial k_\mu}\right|_{k=t p}dt .
$$

The derivative has a free upper slot. Reinstating the Fourier factor $i$ gives a local insertion multiplying $\partial_\mu\zeta$, including the contact terms. This constructs the current order by order when these single-current source terms are admitted. With the sign fixed by the weight $e^{-S/\hbar}$ and local action variation $-\int d^4x\,(\partial_\mu\zeta)j_{-,R}^\mu$, the integrated identity on separated BRST classes reads

$$
\begin{aligned}
 -\int d^4x\,(\partial_\mu\zeta)
 \left\langle j_{-,R}^\mu(x)\prod_{j=1}^m[\mathcal O_j](x_j)\right\rangle
 ={}&\hbar\sum_{\substack{1\le i\le m\\\mathrm{insertions}}}
 (-1)^{|\mathcal O_1|+\cdots+|\mathcal O_{i-1}|}\zeta(x_i)\\
 &\times\left\langle[\mathcal O_1]\cdots[D_1\mathcal O_i]\cdots[\mathcal O_m]\right\rangle .
\end{aligned}
$$

Here $\zeta$ is constant near each insertion, so differentiated contact terms give zero. The weight gives the factor $\hbar$ by $0=\langle\delta\mathcal O\rangle-\hbar^{-1}\langle(\delta S)\mathcal O\rangle$ with the variation placed on the left. Changing a lift adds a $D_0$ boundary. This statement uses one local current insertion, with no multi-current normalization imposed.

**Jet evaluation.** For nonnegative integers $p_j,q_j$ on the $n+1$ spokes put $P=\sum_{\substack{0\le j\le n\\\mathrm{spokes}}}p_j$ and $Q'=\sum_{\substack{0\le j\le n\\\mathrm{spokes}}}q_j$. Start with the polynomial $F_{n+1}(x)=1$ and perform, in descending order $j=n,\ldots,0$, the elementary integrations

$$
\begin{aligned}
 F_j(x)&=(p_j+q_j+1)!\int_0^x t^{p_j}(1-t)^{q_j} F_{j+1}(t)\,dt,\\
 \int_{R_n}\prod_{j=0}^n\alpha_j^{p_j}\beta_j^{q_j}\,d^n\alpha\,d^n\beta
 &=\frac{F_0(1)}{(n+P)!(n+Q')!}.
\end{aligned}
$$

Indeed integrate the product of $u_j^{p_j}v_j^{q_j}e^{-u_j-v_j}$ on positive real variables ordered by descending $u_j/v_j$. Separating the two totals of $u$ and $v$ gives the denominator factorials times the required moment. Alternatively put $u_j=t_j r_j,\ v_j=(1-t_j)r_j$. The Jacobian is $r_j$ per pair, giving the displayed numerator factorials and $1\ge t_0\ge\cdots\ge t_n\ge0$. This is an identity for ordinary simplex moments. It applies after the dimensionally regularized graph integral. For instance the moments of $\alpha_0,\beta_0$ at $n=1$ are $1/3,1/6$. With the binomial expansion of the input shifts and the $n$ antisymmetric derivative pairs, the recursion evaluates every entry using rational numbers and the specified tensors.

## 20. Exact replay

Run from the checkout root with Python 3 and SymPy.

```sh
python3 stage40/verify_bv.py
python3 stage40/verify_bmhv.py
python3 stage41/verify_integral.py
python3 stage41/verify_tensors.py
python3 stage41/verify_balance.py
python3 stage41/verify_square.py
```

[Integral](verify_integral.py) checks the squared matter line, differentiates the inverse parameter map and evaluates every cut determinant for two rational sets at each $1\le n\le5$. It enumerates the simple saturated rooted graphs and output placements through $n=3$. [Tensors](verify_tensors.py) builds the vertices from the three monomials and compares every one- and two-loop species word with [the C135 table](../stage31/q2general/q2_table_C135.json). It also tests the slot permutations for every cut through $n=5$. [Gradings](verify_balance.py) checks the dimension and spin bounds, the integrated multiplicities, the pair rotations and the rank-six symbol in §18.

[Compositions](verify_square.py) computes the terms $Q_i Q_{n-i}$ independently on vector words through $n=4$, and on mixed matter words through $n=3$. It uses the $SU(2)$ adjoint plus a singlet, and the $U(1)$ weights $1,-1,0$, each with a nonzero invariant cubic. The difference between the number of $\gamma$ and $\beta$ slots increases by three per potential vertex and is unchanged by a gauge vertex. Hence the input and output species fix the coupling monomial in each test. For example, in the third vector word, strip the common factor $g^5/(32\pi^2)^3$. The four contributions at order three to the output selected in the script are

$$
 -\frac4{405}+\frac2{15}-\frac{26}{405}-\frac8{135}
 =\frac{-4+54-26-24}{405}=0 .
$$

Reversing any single term makes this coefficient nonzero. These are finite checks of the analytic identities.
