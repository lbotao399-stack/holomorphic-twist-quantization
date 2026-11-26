# The two-point Ward identity along a generator (one loop)

Conventions and definitions: [`../definitions.md`](../definitions.md) (equivariant quantisation $I_{\mathfrak g}[T]$, renormalised observables $M[T]$, quantum differential $d_T$, local representative $L$, components, two-point function). $\mathfrak g=\mathfrak{psl}(4|4)$, gauge algebra $\mathfrak{su}(N)$, all fields adjoint.

This closes the hypothesis left open in the adjointness theorem of the earlier manuscript (`ch08_definitions.tex`, Thm "Adjointness": "the two-point function satisfies, for every $Y$, the Ward identity ..."). The proof is the arity-one analogue of that manuscript's own arity-zero argument (Prop. "Properties of the two-point function" (i)).

## Statement

**Theorem W.** Assume a one-loop equivariant quantisation, i.e. at scale $T$
$$
(d_{CE}+Q)\,I_{\mathfrak g}[T]+\tfrac12\{I_{\mathfrak g}[T],I_{\mathfrak g}[T]\}_T+\hbar\Delta_T I_{\mathfrak g}[T]=0\pmod{\hbar^2}.
$$
Let $O_1,O_2$ be gauge-invariant local operators of degree $0$ with disjoint supports, with local representatives, and with $L(O_a)^{(0)}=0\pmod{\hbar^2}$. Let $Y\in\mathfrak g$ be a generator along which the arity-one components of $O_a[T]$, $L(O_a)[T]$ and of their two-point cochain converge as $T\to\infty$. Then
$$
\big\langle L(O_1)^{(1)}(Y),\,O_2\big\rangle+(-1)^{|Y||O_1|}\big\langle O_1,\,L(O_2)^{(1)}(Y)\big\rangle=0\pmod{\hbar^2}.
$$
With $L(O)^{(1)}(Y)=-\Lambda^{(1)}(Y)O$ this is the identity $\langle\Lambda^{(1)}(Y)O_1,O_2\rangle=-(-1)^{|Y||O_1|}\langle O_1,\Lambda^{(1)}(Y)O_2\rangle$ assumed in the earlier adjointness theorem.

The convergence condition holds along $P_b$, $\mathfrak{so}(V)$, $\mathfrak{so}(W^\perp_{\mathbb R})$, $\Delta$, $\Sigma$ ($Q$, $\bar Q$) and $\Sigma^*$ ($S$, $\bar S$). It fails along $K_b$, whose components contain $\log T$; see the boundary below.

## Proof

Sources $t_1,t_2$ square-zero, of the parities of $O_1,O_2$. At cutoff $\varepsilon$,
$$
J(t)=J+t_1O_1(\varepsilon)+t_2O_2(\varepsilon),\qquad J=I_{\mathfrak g}-I^{CT}_{\mathfrak g}[\varepsilon]-F_{\mathfrak g},
$$
$$
I(t)[T]:=\lim_{\varepsilon\to0}W\big(P(\varepsilon,T),J(t)\big)=I_{\mathfrak g}[T]+t_1O_1[T]+t_2O_2[T]+t_1t_2\,\Gamma_T(O_1,O_2).
$$

1. Defect vertex of $J(t)$:
$$
\mathcal D(t)=(d_{CE}+Q)J(t)+\tfrac12\{J(t),J(t)\}_\varepsilon+\hbar\Delta_\varepsilon J(t)
=\mathcal D+t_1\mathcal D_1+t_2\mathcal D_2+t_1t_2\,\{O_1(\varepsilon),O_2(\varepsilon)\}_\varepsilon .
$$
The last term contracts $O_1$ with $O_2$ through $K_\varepsilon$. For disjoint supports at distance $d$ it is $O(e^{-d^2/8\varepsilon})$ and drops out as $\varepsilon\to0$.

2. Flow of the defect (the transfer identity $(d_{CE}+Q+\hbar\Delta_T)e^{W(P(\varepsilon,T),J)/\hbar}=e^{\hbar\partial_{P(\varepsilon,T)}}(d_{CE}+Q+\hbar\Delta_\varepsilon)e^{J/\hbar}$):
$$
(d_{CE}+Q+\hbar\Delta_T)\,e^{I(t)[T]/\hbar}=\hbar^{-1}\big(t_1\,(L O_1)[T]+t_2\,(L O_2)[T]+t_1t_2\,\Xi_T\big)\,e^{I(t)[T]/\hbar},
$$
with $\Xi_T=\Gamma_T(LO_1,O_2)+(-1)^{|O_1|}\Gamma_T(O_1,LO_2)$. The order-$t_a$ parts are the definition of the local representative together with the quantum master equation. The order-$t_1t_2$ part is the flow of $t_1t_2$ times the two linear defects, by step 1.

3. Coefficient of $t_1t_2$, using the product rule of $\Delta_T$:
$$
d_T\,\Gamma_T(O_1,O_2)+\{O_1[T],O_2[T]\}_T=\Gamma_T(LO_1,O_2)+(-1)^{|O_1|}\Gamma_T(O_1,LO_2),
$$
with $d_T=d_{CE}+Q+\{I_{\mathfrak g}[T],-\}_T+\hbar\Delta_T$.

4. Evaluate at the zero field $e=0$, arity one along $Y$, $T\to\infty$, term by term on the left:
   - $(Q\,\cdot)|_{e=0}=0$, since $Q$ is induced by a linear operator on the fields;
   - $d_{CE}$ raises arity, and the arity-zero cochain $\Gamma^{(0)}$ has no ghosts, so the arity-one part of $d_{CE}\Gamma$ is zero;
   - $\{I_{\mathfrak g}[T],\Gamma\}_T|_{e=0}$ needs a term of $I_{\mathfrak g}[T]$ linear in the fields. Constant colour rotations are a symmetry of the action, of the gauge fixing and of the regulator, hence of $I_{\mathfrak g}[T]$ at every arity. Every field is adjoint, and the adjoint of $\mathfrak{su}(N)$ has no invariant vector, so there is no linear term, local or not;
   - $\hbar\Delta_T\Gamma|_{e=0}$ and $\{O_1[T],O_2[T]\}_T|_{e=0}$ carry $K_T$, which tends to $0$ as $T\to\infty$ in every convergent component.

   The left side vanishes. On the right, expand by arity:
$$
\Gamma(LO_1,O_2)^{(1)}(Y)=\Gamma^{(0)}\big(L(O_1)^{(1)}(Y),O_2\big)+\Gamma^{(1)}(Y)\big(L(O_1)^{(0)},O_2\big),
$$
   and the second term vanishes by $L(O_1)^{(0)}=0$. The same holds for $O_2$. The remaining two terms are the statement, with the Koszul sign of moving $Y$ past $O_1$. $\square$

## Boundary

- **Proved:** the identity along every generator whose arity-one components converge at $T=\infty$. Inputs: a one-loop equivariant quantisation, disjoint supports, local representatives with $L^{(0)}=0$.
- **Not covered:** $K_b$, and arity two along $(\eta_1,\eta_2)$ with $\Gamma(\eta_1,\eta_2)|_V\neq0$. At finite $T$ the terms $\hbar\Delta_T\Gamma|_{e=0}$ and $\{O_1[T],O_2[T]\}_T|_{e=0}$ remain; the identity along $K_b$ needs their evaluation or a separate argument.
- **Consequence for the adjointness theorem.**
  - The reflection form $\langle-\Lambda(X)a,b\rangle_n=\langle a,-\Lambda(X^{\dagger_n})b\rangle_n$ now needs only reflection compatibility of the scheme, for every $X$ except $K_b$.
  - The radial form uses the Cayley map $\exp(\tfrac\pi4\delta^\hbar)$, $\delta^\hbar=\Lambda^{(1)}(P_n)-\Lambda^{(1)}(K_n)$, so it still depends on the $K$ direction (K₁ and its finite-$T$ definition).
