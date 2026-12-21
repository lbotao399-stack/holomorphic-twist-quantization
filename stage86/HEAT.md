# Why point subtractions preserve the connected count

[Input count](README.md#2-higher-powers-from-the-same-data-structure) · [Local construction](../stage81/README.md#3-local-output-including-overlapping-subtractions) · [The different question of collision tests](../stage84/SCALE.md#3-collision-coefficients)

## 1. Separate the factors of one insertion before pairing

At positive cutoffs use an arbitrary signed bare bulk $I^B$ of nonnegative loop order. For a **single** point observable $f$, before its operator counterterm, take
$$
 A_\varepsilon(f)=
 \frac{e^{\hbar\partial_P}(f e^{I^B/\hbar})}
      {e^{\hbar\partial_P} e^{I^B/\hbar}}.
$$
The scale $L$ of the heat line $P$ is fixed. The map is unital. At a fixed point $x$ polarize an even polynomial $X$ in the jets there. Then
$$
 W_{A_\varepsilon}(X)=
 \hbar\log e^{\hbar\partial_P} e^{(I^B+X)/\hbar}
 -\hbar\log e^{\hbar\partial_P} e^{I^B/\hbar}.
$$
The two expressions use completely smooth lines, including the contact profiles. On the right occurrences of $X$ are separate vertices at the **same** $x$. Only connected graphs meeting at least one of them survive. A graph with $v$ total vertices, $e$ edges and vertex loop labels $n_i$ has power
$$
 e-v+1+\sum_{\substack{i\\\mathrm{vertices}}}n_i\ge0 .
$$
Identifying $r$ of its tested vertices to form the one composite would add $r-1$ cycles. The $r-1$ corresponding momentum integrations are present already in this connected calculation. The result applies separately to the coefficient of each form in a family of gauges. Replacing the heat operation by the smooth acyclic projection at $L$, including evaluation on retained fields, has the same proof.

## 2. Renormalizing the root

Use local minimal heat subtraction and keep all open fields. Let $C_\varepsilon$ now be the **linear** bare point insertion map at $I$, including its identity term. Its other coefficients are singular local terms. They are negative powers times polynomials in $\log\varepsilon$ or positive powers of $\log\varepsilon$ at exponent zero. This space is closed under multiplication. In particular every coefficient of $W_{C_\varepsilon}(X)-X$ is purely singular, by expanding the logarithm about $e^{X/\hbar}$. The unit has no incident line and has no subtraction. Bulk counterterms are already in $I^B$.

The renormalized point map $T_L$ is the limit of $A_\varepsilon C_\varepsilon$ with all subgraphs subtracted. This includes derivatives on the insertion test. Move them to the coefficient at $x$ by integration by parts. At fixed smooth external fields the coefficients have limits as smooth functions of $x$ locally, including each fixed derivative. In flat space translate the root to the origin and translate the bulk tests and external fields together. Derivatives in $x$ then act only on these smooth inputs. The renormalized distributions converge there with uniform bounds on bounded test sets. Thus a finite product of these coefficients has a limit at the same $x$. One need not multiply unsmeared quantum fields at $x$ for this argument.

Suppose a negative power survives in $W_{C_\varepsilon}$. Take the first such test degree, then lowest power, then lowest number of interactions. At each fixed test degree there is a lower bound on powers. In
$$
 W_{A_\varepsilon C_\varepsilon}
   = W_{A_\varepsilon}\big(W_{C_\varepsilon}(X)\big)
$$
all terms nonlinear in the inner argument use strictly lower positive test degrees. They cannot contribute to this power by §1. In the linear term the zeroth-loop, zero-interaction action of $A_\varepsilon$ is the identity. The remaining terms would need an earlier negative coefficient. Thus the first negative coefficient on the left is precisely that singular coefficient of $W_{C_\varepsilon}$. It must have a finite limit, which forces it to vanish. This proves the bound on the bare counterterm cumulants and hence on $W_{T_L}$. An explicit positive-loop bulk change is allowed throughout the argument. At a single point this proof includes overlapping root and bulk subtractions by using the already renormalized single-insertion limit.

## 3. Order of the local master field

Write $W_L(I)$ for the effective action and $T_L=d(W_L)_I$ for the one-point derivative just treated. For the local master field $D_{\rm loc}(I)$ and the effective one $\mathcal E_L$,
$$
 \mathcal E_L(W_L(I))=d(W_L)_I D_{\rm loc}(I).
$$
Differentiate in the point direction. Let $s_{\rm loc}=d(D_{\rm loc})_I$, $s_L=d(\mathcal E_L)_{W_L(I)}$. At an arbitrary bulk the exact tangent equation is
$$
 s_L T_L=(d_I T_L)[D_{\rm loc}(I)]+T_L s_{\rm loc}.                       \tag{1}
$$
All graded variations here are even after right polarization. The first term matters away from a solution, for example in differentiating an action change. The effective tangent is a derivation plus a constant contraction multiplied by $\hbar$:
$$
 s_L=M+\{W_L,-\}_{K_L}+\hbar\Delta_{K_L}.
$$
The [shift terms](../stage84/SHIFT.md) are first order. In a parameter family the de Rham derivative acts also on the coefficients. Equivalently work at fixed input tests and put parameter derivatives of $W_{T_L}$ on the left. In every case $S_{s_L}$ has no negative powers by the second-order product rule. Apply (1) to $e^{X/\hbar}$ and divide by $T_L(e^{X/\hbar})/\hbar$. This gives
$$
 d(W_{T_L})_X S_{s_{\rm loc}}(X)
 = S_{s_L}(W_{T_L}(X))
     -(d_I W_{T_L}(X))[D_{\rm loc}(I)] .
$$
The entire right side has the bound. The derivative on the left is injective at leading order by the same test-degree and interaction induction, its constant tree map at zero coupling being the identity on arbitrary smooth field jets. The first negative coefficient is therefore zero. This proves the bound for the local operator differential and for the one-form generator $u_t$. In particular no assumption on the Hessian rank of a counterterm enters.

The infinitesimal action of a constant bulk generator $\Psi$ on a point direction is the derivative of $s_{\rm loc}$ on that direction with respect to the bulk along $\Psi$, with the source order fixed by the flow convention. This follows by symmetry of the polarized second derivative. It inherits the bound. A time dependent even generator $u_t$ with this property exponentiates to a map with the bound. For $\dot T=-u_tT$ one has
$$
 \partial_t W_T(X)=-S_{u_t}(W_T(X)).
$$
Iteration uses nonnegative powers only. At order zero a derivation acts by substitution. This covers the gauge paths, the bulk restoration and the retained normal form.

## 4. Local graph projection, including the short tail

Write $p$ for the actual split-to-retained graph projection and $p_L^W$ for its smooth, normalized effective version. The [two endpoint identity](../stage81/README.md#3-local-output-including-overlapping-subtractions) differentiated on one independent label gives
$$
 T_L^H p=p_L^W T_L^S,\qquad
 W_{T_L^H}\big(W_p(X)\big)=W_{p_L^W}\big(W_{T_L^S}(X)\big).
$$
Here $T_L^H$ uses the induced retained action, $T_L^S$ the split one. Sections 1–2 give the bound on the right and on the outer map on the left. A first negative coefficient of $W_p$ would enter on the left through the tree identity at zero coupling, so it vanishes. This proves the result without evaluating a coincident contact as an unregulated delta. The identical leading-coefficient argument proves the bound for local comparisons of two point prescriptions satisfying §2 with the same effective target. A freely specified finite change is covered by [the precise condition](README.md#3-which-finite-terms-qualify).

The occurrences of $X$ in this calculation generate **one** composite. For several independent local labels the collision counterterms instead come from the sourced action before taking its derivatives. The diagonal of already renormalized separated observables does not supply them.
