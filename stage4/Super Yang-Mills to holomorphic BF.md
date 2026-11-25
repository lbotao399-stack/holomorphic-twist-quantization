# Super Yang–Mills: the chain and the classical limit

Pure $\mathcal N=1$ super Yang–Mills with off-shell multiplet $(V_\mu,\lambda,\bar\lambda,D)$, ghost $c$, antighost $c'$, multiplier $B$, all matrix-valued; flat Euclidean four-space; one commuting chiral ghost $\xi_0=(1,0)$. Conventions of Stage 1. Matter is not treated in this note.

Two things are done. The classical statement is proved and machine-checked: eliminating the acyclic sector of the twisted theory at tree level gives exactly holomorphic BF theory. The quantum chain is assembled from Stages 1–3 and two uses of Costello–Gwilliam's fibration theorem; nothing new is computed at loop level.

## The twisted action

With $D_\mu=\partial_\mu+[V_\mu,\cdot\,]$, $F_{\mu\nu}=\partial_\mu V_\nu-\partial_\nu V_\mu+[V_\mu,V_\nu]$ and coupling absorbed in the fields, write the minimal action as the free part of Stage 1 plus nine cubic colour-traced structures and one quartic structure with undetermined coefficients. The classical master equation at cubic order has a one-dimensional solution space, and at quartic order fixes the last coefficient:

$$
\begin{aligned}
S&=\operatorname{tr}\Big[\tfrac14F_{\mu\nu}F_{\mu\nu}+i\bar\lambda\bar\sigma^\mu D_\mu\lambda-\tfrac12D^2
+V^+_\mu\big(D_\mu c+\xi\sigma^\mu\bar\lambda\big)
+\lambda^+\big(-iF_{\mu\nu}\sigma^{\mu\nu}\xi+D\xi+[\lambda,c]\big)\\
&\qquad+\bar\lambda^+[\bar\lambda,c]+D^+\big(i\,\xi\sigma^\mu D_\mu\bar\lambda+[D,c]\big)+c^+cc+c'^+B\Big].
\end{aligned}
$$

The gauge-fixed frame is reached by $\Phi^+\to\Phi^++\partial\Psi_\xi/\partial\Phi$ with $\Psi_\xi=\operatorname{tr}c'(\partial\!\cdot\!V+iD)$. Its quadratic part reproduces the twisted differential of Stage 1 on every generator, which cross-checks the two constructions against each other.

## Proposition — the classical limit is holomorphic BF

Let $\mathcal E=\mathcal E_{\rm hol}\oplus\mathcal E_{\rm ac}$ be the splitting of Stage 1 and $h'$ the constant contracting homotopy. The tree-level pushforward of the twisted interaction (the classical limit in *Ultralocal pushforward*) is

$$
I_{\rm hol}=\tfrac12\langle B,[A,A]\rangle,\qquad A\in\Omega^{0,\bullet}(\mathbb C^2,\mathfrak g)[1],\quad B\in\Omega^{2,\bullet}(\mathbb C^2,\mathfrak g^*),
$$

up to one overall constant: the cubic vertex of holomorphic BF theory, with no vertex of arity four or higher.

*Proof.* Three additive quantities are conserved by the twisted gauge-fixed action, by the BV pairing and by the splitting: the twisted degree; the weight $w=\Delta'+{\rm tdeg}$, where $\Delta'=\Delta+R/2$ is the engineering dimension shifted so that $\xi_0$ is dimensionless; and the charge of the rotation $U(1)'\subset U(1)_L\times U(1)_R$ that fixes $\xi_0$. The action density has $w=4$ and charge $0$; $h'$ is a constant matrix of weight $0$, so every tree is again a local density of weight $4$ whose coefficients are polynomials in the momenta. On the minimal coordinates:

| coordinate | leading field | tdeg | $w$ | charge |
|---|---|---|---|---|
| $c$ | $c$ | $1$ | $1$ | $0$ |
| $A^{0,1}$ | $V_1+iV_2,\ V_3-iV_4$ | $0$ | $1$ | $1$ |
| $A^{0,2}$ | $\lambda_2$ | $-1$ | $1$ | $2$ |
| $B^{2,0}$ | $\lambda_2^+$ | $0$ | $2$ | $-2$ |
| $B^{2,1}$ | $V_1^+-iV_2^+,\ V_3^++iV_4^+$ | $-1$ | $2$ | $-1$ |
| $B^{2,2}$ | $c^+$ | $-2$ | $2$ | $0$ |

A momentum has $w=1$ and charge $\pm1$. So charge $=1-{\rm tdeg}$ on $A$-type and $-2-{\rm tdeg}$ on $B$-type coordinates. A reduced vertex with $n_A$, $n_B$ legs and $n_\partial\ge0$ derivatives needs $n_A+2n_B+n_\partial=4$ and total tdeg $0$:

- arity $\ge5$: impossible, since $n_A+2n_B\ge5$;
- arity $4$: four $A$ legs and no derivative; the charge is $4-0\ne0$;
- arity $3$ with three $A$ legs and one derivative: charge $3\pm1\ne0$;
- arity $3$ with one $B$ and two $A$ legs, no derivative: charge $-2+2-0=0$, allowed. With total tdeg $0$ the possibilities are $B^{2,2}cc$, $B^{2,1}cA^{0,1}$, $B^{2,0}A^{0,1}A^{0,1}$, $B^{2,0}cA^{0,2}$.

Hence the reduced action is the free part plus $\tfrac12\langle B,m(A,A)\rangle$ with a constant-coefficient bilinear $m$ of form degree zero. No tree contributes at arity three, so this vertex is the restriction of the cubic interaction. The reduced action satisfies the master equation, which says that $\bar\partial$ is a derivation of $m$ and $m$ satisfies Jacobi. A constant-coefficient, rotation-equivariant product on $\Omega^{0,\bullet}(\mathbb C^2)$ for which $\bar\partial$ is a derivation is a multiple of the wedge product, so $m=a\,[\,\cdot\wedge\cdot\,]$. $\square$

Machine confirmation, independent of the symmetry argument: the restricted cubic vertex contains exactly those four types, each with one $B$ leg and momentum-independent coefficients; the reduced quartic vertex vanishes, and its three pieces (contact term, $s$-channel tree, $t$-channel tree) vanish separately after restriction although none vanishes before; the reduced cubic vertex is closed and satisfies Jacobi by itself.

Which original vertices survive: $B^{2,1}cA^{0,1}$ comes from $V^+[V,c]$, $B^{2,2}cc$ from $c^+cc$, $B^{2,0}cA^{0,2}$ from $\lambda^+[\lambda,c]$, and $B^{2,0}A^{0,1}A^{0,1}$ from the supersymmetry source term $-i\lambda^+\sigma^{\mu\nu}\xi[V_\mu,V_\nu]$. The physical vertices $F^2$ and $\bar\lambda[V,\lambda]$ restrict to zero.

## The chain for super Yang–Mills

Assume an equivariant quantization $\{I[L](\xi)\}$ in Lorenz–Feynman gauge exists (the anomaly question of *All-order QME*; for pure super Yang–Mills the gauge algebra is semisimple and there is no matter trace).

1. **To the half-supersymmetric gauge.** The family $\Psi_s=\operatorname{tr}c'(\partial\!\cdot\!V+isD-\tfrac{1-s^2}2B)$ is a path of gauge fixing operators of the untwisted complex (Stage 1, R1). Costello–Gwilliam II, Theorem 7.5.0.1, applied coefficientwise in $\xi$, transports the quantization along it.
2. **Twist is specialization.** By *Twist as specialization*, $J^{\rm tw}[L]=\Upsilon_L(I[L](\xi_0)-q)$ is a quantization of the twisted theory on $\mathcal E$ in the gauge $G_\xi$. Its hypotheses concern the free part only and hold here.
3. **Change of polarization.** $G_\xi\to G_{\rm mid}\to G_{\rm split}$ is a piecewise-linear path of gauge fixing operators of the twisted complex (Stage 1, R5). The same theorem transports the quantization to the split gauge.
4. **Pushforward.** By *Ultralocal pushforward*, $Z_{\rm hol}[L]=R\,e^{\hbar\kappa_L\partial_{h'}}Z[L]$ is a quantization on $\mathcal E_{\rm hol}$ in the gauge $\bar\partial^*$ with the scalar heat kernel, and by the Proposition its classical limit is holomorphic BF theory.

**Conclusion.** Under the stated assumption, "quantize then twist" produces a quantization of holomorphic BF theory on $\mathbb C^2$ in the gauge $\bar\partial^*$. Steps 2 and 4 are exact formulas at each scale; steps 1 and 3 are homotopies supplied by the fibration theorem along explicit paths.

What is still missing for "equals twist then quantize" is uniqueness: that every quantization of holomorphic BF theory compatible with the symmetries is homotopic to the one built directly in the gauge $\bar\partial^*$. That is Stage 5.

## Checks

`check_sym.py`, exact arithmetic with colour-ordered elementary-matrix assignments (so each identity is a colour-ordered component, valid for matrix Lie algebras):

| | What | Result |
|---|---|---|
| S1 | cubic master equation, nine unknown coefficients | solution space of dimension one; coefficients as displayed |
| S2 | quartic master equation | $\tfrac14\operatorname{tr}[V_\mu,V_\nu]^2$ |
| S3 | gauge-fixed free part vs Stage 1 twisted differential | equal on every generator |
| S4 | restricted cubic vertex | the four BF types only; constant coefficients; same at a second momentum set |
| S5 | reduced quartic: contact, $s$-tree, $t$-tree | each vanishes after restriction; each is nonzero before |
| S6 | reduced cubic vertex | closed; self-bracket vanishes |

## Proof boundary

Established: the twisted action and its coefficients; the Proposition (symmetry argument for all arities, machine confirmation through arity four); the assembly of the chain from results proved in Stages 1–3.

Not established here:

- the existence of the equivariant quantization, and steps 1 and 3 beyond exhibiting the paths and citing the fibration theorem; in particular I have not re-derived that theorem with the rigid ghost as a parameter;
- any loop computation in the gauge theory;
- the normalization that turns the displayed coefficients into the wedge product (the constant $a$ and the scaling of the minimal basis);
- matter: the hypotheses of steps 1–4 hold with charged chiral multiplets, but the analogue of the Proposition (holomorphic BF coupled to $\beta\gamma$ with $\bar f$) is not checked, and with a generic superpotential the charge $U(1)'$ needs spurions;
- uniqueness of the holomorphic quantization and the matching of anomalies (Stage 5); observables (Stage 6).
