# 2 Ward identities, the quantum differential and its freedom

A sourced master equation defines $s_n$ in any regulator.

Sections 3–8 specialize to proper time.

Use the Euclidean metric $\delta_{\mu\nu}$ on $\mathbb{R}^4$ and weight $\mathrm{e}^{-S/\hbar}$ (Appendix A).

## 2.1 The master equation as the generating Ward identity

The variation $\Phi^\Lambda \mapsto \Phi^\Lambda + \epsilon R^\Lambda[\Phi]$ in $\int\mathcal{D}\Phi\,\mathrm{e}^{-S_{\mathrm{phys}}/\hbar}$ gives the insertion, action and Jacobian terms of the Schwinger–Dyson identity [10].

The BV identity combines them [1, 9].

Each $\Phi^\Lambda$ has an opposite-parity source $\Phi^\ddagger_\Lambda$ of ghost number $-1 - \mathrm{gh}(\Phi^\Lambda)$. The extended action is $S = S_{\mathrm{phys}} + \int\mathrm{d}^4x\,R^\Lambda[\Phi]\Phi^\ddagger_\Lambda + \cdots$.

The antibracket and the BV Laplacian are

$$
\{F, G\} := \sum_{\substack{\Lambda\\\mathrm{fields}}}\int\mathrm{d}^4x\,\Big(\frac{\delta_r F}{\delta\Phi^\ddagger_\Lambda}\frac{\delta_l G}{\delta\Phi^\Lambda} - \frac{\delta_r F}{\delta\Phi^\Lambda}\frac{\delta_l G}{\delta\Phi^\ddagger_\Lambda}\Big),\qquad
\Delta_{\mathrm{BV}} := \sum_{\substack{\Lambda\\\mathrm{fields}}}(-1)^{|\Phi^\Lambda|+1}\int\mathrm{d}^4x\,\frac{\delta_l}{\delta\Phi^\Lambda(x)}\frac{\delta_l}{\delta\Phi^\ddagger_\Lambda(x)}, \tag{2.1}
$$

so that $\{\Phi^\ddagger_\Lambda(x), \Phi^\Sigma(y)\} = \delta_\Lambda{}^\Sigma\delta^{(4)}(x-y)$.

$s_0\mathcal{O} := \{S, \mathcal{O}\}$ acts by field symmetries and antifield equations of motion. The subscript in $s_n$ counts loops.

Applying the BV Laplacian to the weight gives

$$
-\hbar\Delta_{\mathrm{BV}}\,\mathrm{e}^{-S/\hbar} = -\frac{1}{\hbar}\Big(\tfrac{1}{2}\{S, S\} - \hbar\Delta_{\mathrm{BV}}S\Big)\mathrm{e}^{-S/\hbar}, \tag{2.2}
$$

The quantum master equation (QME) is $\frac{1}{2}\{S, S\} - \hbar\Delta_{\mathrm{BV}}S = 0$.

With cutoff $\varepsilon$, bracket $\{-,-\}_\varepsilon$, Laplacian $\Delta_\varepsilon$ and counterterms $S_{\mathrm{tot}}(\varepsilon) = S_{\mathrm{reg}}(\varepsilon) + \sum_{\substack{\ell\ge 1\\\mathrm{loop\ orders}}}\hbar^\ell S^{\mathrm{CT}}_\ell(\varepsilon)$, elementary correlators obey

$$
\lim_{\varepsilon\to 0}\Big\langle \Phi_1(x_1)\cdots\Phi_m(x_m)\,\Big(\tfrac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_\varepsilon - \hbar\Delta_\varepsilon S_{\mathrm{tot}}\Big)\Big\rangle = 0, \tag{2.3}
$$

In gauge theory this is the Slavnov–Taylor identity.

## 2.2 Loop corrections on composite operators

Couple each local operator $\{\mathcal{O}_I(x)\}$ to a source $J^I(x)$ of opposite ghost number.

$S^{\mathrm{CT}}_n$ renormalizes the action. $\mathcal{O}^{\mathrm{CT}}_{I,n}$ subtracts collisions at each insertion.

To first order in the sources

$$
S_J := S + \sum_{\substack{n\ge 1\\\mathrm{loop\ orders}}}\hbar^n S^{\mathrm{CT}}_n + \sum_{\substack{I\\\mathrm{local\ basis}}}\int\mathrm{d}^4x\,[\mathcal{O}_I](x)\,J^I(x),\qquad
[\mathcal{O}_I] := \mathcal{O}_I + \sum_{\substack{n\ge 1\\\mathrm{loop\ orders}}}\hbar^n\mathcal{O}_{I,n}^{\mathrm{CT}} . \tag{2.4}
$$

> Order $J^0$ gives (2.3). At $J^1$ the defect is local. For arbitrary fields and antifields probed outside $J$,

$$
\lim_{\varepsilon\to 0}\Big\langle \Phi_1(x_1)\cdots\Phi_m(x_m)\,\Big(\tfrac{1}{2}\{S_{\mathrm{tot}}, S_{\mathrm{tot}}\}_\varepsilon - \hbar\Delta_\varepsilon S_{\mathrm{tot}}\Big)\Big\rangle = 0, \tag{2.3}
$$

$$
\lim_{\varepsilon\to 0}\Big\langle\Phi_1\cdots\Phi_m\Big(\tfrac{1}{2}\{S_J, S_J\}_\varepsilon - \hbar\Delta_\varepsilon S_J\Big)\Big\rangle_J
= \sum_{\substack{I\\\mathrm{local\ basis}}}\int\mathrm{d}^4x\,\Big\langle\Phi_1\cdots\Phi_m\,[\hat{s}\mathcal{O}_I](x)\Big\rangle\,J^I(x) + \mathcal{O}(J^2). \tag{2.5}
$$

> **Definition 2.1** (Quantum BV differential and quantum supercharge).

Fix the counterterms of (2.4) by the order-$J^0$ master equation.

$$
S_J := S + \sum_{\substack{n\ge 1\\\mathrm{loop\ orders}}}\hbar^n S^{\mathrm{CT}}_n + \sum_{\substack{I\\\mathrm{local\ basis}}}\int\mathrm{d}^4x\,[\mathcal{O}_I](x)\,J^I(x),\qquad
[\mathcal{O}_I] := \mathcal{O}_I + \sum_{\substack{n\ge 1\\\mathrm{loop\ orders}}}\hbar^n\mathcal{O}_{I,n}^{\mathrm{CT}} . \tag{2.4}
$$

Equation (2.5) defines $\hat{s} = s_0 + \hbar s_1 + \hbar^2 s_2 + \cdots$, with $n$-loop coefficient $s_n$ and $\hat{s}^2 = 0$.

Write $\hat{s}|_{\xi^k}$ for supersymmetry-ghost degree $k$. Then $\hat{s}|_{\xi^1}$ induces $Q_\hbar = Q_0 + \hbar Q_1 + \hbar^2Q_2 + \cdots$ on the ghost-number-zero cohomology of $\hat{s}|_{\xi^0}$ (gauge invariants modulo field equations).

Modulo $\mathrm{SU}(2)_+\times\mathbb{C}^\times_R$ a nonzero chiral $\xi$ equals $\xi_0{}^a = \delta^a{}_-$. Its charge $Q_- := \xi_0{}^aQ_a$ satisfies

$$
s_0 = s_{\mathrm{BRST}} + Q_-,\qquad s_{\mathrm{BRST}}^2 = s_{\mathrm{BRST}}Q_- + Q_-s_{\mathrm{BRST}} = Q_-^2 = 0 . \tag{2.6}
$$

From now on $\xi = \xi_0$.

## 2.3 Field redefinitions, coupling shifts and operator redefinitions

The remaining finite local shifts are

$$
S \;\longmapsto\; S + \sum_{\substack{n\ge 1\\\mathrm{loop\ orders}}}\hbar^n\,\delta S_n,\quad s_0\,\delta S_n = 0,\qquad\qquad
[\mathcal{O}] \;\longmapsto\; \Big[\mathcal{O} + \sum_{\substack{n\ge 1\\\mathrm{loop\ orders}}}\hbar^n\,\mathcal{O}_n\Big], \tag{2.7}
$$

Here $\mathcal{O} \mapsto \mathcal{O}_n$ preserves quantum numbers. Write $(A)_n$ for its value on $A$.

$\delta S_n = \{S, F_n\} = s_0F_n$ changes field coordinates and preserves cohomology.

A class $[\delta S_n] \neq 0$ in $H^0(\mathscr{O}_{\mathrm{loc}}, s_0)$ shifts $g, W, \overline{W}$. Here $\mathscr{O}_{\mathrm{loc}}$ consists of integrated local polynomials in fields and antifields.

Equating the variations of $[\mathcal{O}]'$ conjugates $\hat{s}$:

$$
\hat{s}'\mathcal{O} + \sum_{\substack{n\ge 1\\\mathrm{loop\ orders}}}\hbar^n\big(\hat{s}'\mathcal{O}\big)_n = \hat{s}\Big(\mathcal{O} + \sum_{\substack{n\ge 1\\\mathrm{loop\ orders}}}\hbar^n\mathcal{O}_n\Big), \tag{2.8}
$$

and order by order in $\hbar$

$$
\begin{aligned}
s_1'\mathcal{O} &= s_1\mathcal{O} + s_0\mathcal{O}_1 - (s_0\mathcal{O})_1,\\
s_2'\mathcal{O} &= s_2\mathcal{O} + s_0\mathcal{O}_2 - (s_0\mathcal{O})_2 + s_1\mathcal{O}_1 - (s_1'\mathcal{O})_1 .
\end{aligned} \tag{2.9}
$$

If the first shift occurs at $\hbar^n$, its action is

$$
\big(\hat{s}' - \hat{s}\big)\mathcal{O} = \hbar^n\Big(\{\delta S_n,\, \mathcal{O}\} + s_0\mathcal{O}_n - (s_0\mathcal{O})_n\Big) + \mathcal{O}(\hbar^{n+1}), \tag{2.10}
$$

For a field redefinition, $\{\delta S_n, \mathcal{O}\} = s_0\{F_n, \mathcal{O}\} - \{F_n, s_0\mathcal{O}\}$ is an $s_0$-commutator.

## 2.4 The invariant content: BPS pages

Let $\mathcal{F}$ be the algebra of local operators at a point.

At ghost number zero, $\mathrm{BPS}_1 := H^\bullet(\mathcal{F}, s_0)$ consists of gauge-invariant $Q_-$-closed operators modulo $Q_-$-exact operators and field equations [4, 3].

Filter $(\mathcal{F}[[\hbar]], \hat{s})$ by powers of $\hbar$ [17, §5.4].

> **Definition 2.2** (BPS pages).

For $r \ge 1$, $\mathcal{O} \in \mathcal{F}$ is closed if $\hat{s}(\mathcal{O} + \hbar\mathcal{O}_1 + \cdots + \hbar^{r-1}\mathcal{O}_{r-1}) \in \hbar^r\mathcal{F}[[\hbar]]$ with $\mathcal{O}_k \in \mathcal{F}$. A boundary $\mathcal{B}$ satisfies $\hat{s}\mathcal{W} \in \hbar^k\mathcal{B} + \hbar^{k+1}\mathcal{F}[[\hbar]]$ for $\mathcal{W}$ and $k

The $r$-th BPS page and its differential $(\mathrm{BPS}_r, d_r)$ are

$$
\mathrm{BPS}_r := \frac{\{r\text{-cycles}\}}{\{r\text{-boundaries}\}},\qquad
d_r[\mathcal{O}] := \big[s_r\mathcal{O} + s_{r-1}\mathcal{O}_1 + \cdots + s_1\mathcal{O}_{r-1}\big],\qquad \mathrm{BPS}_{r+1} = H(\mathrm{BPS}_r, d_r). \tag{2.11}
$$

If $d_r[\mathcal{O}] = [\mathcal{B}]$, $([\mathcal{O}], [\mathcal{B}])$ lifts at loop order $r$. Survivors on all pages are quantum BPS operators.

> By (2.9) the shift of $s_1\mathcal{O}$ is $s_0\mathcal{O}_1 - (s_0\mathcal{O})_1$, which is $s_0$-exact on $s_0$-closed inputs:

$$
\begin{aligned}
s_1'\mathcal{O} &= s_1\mathcal{O} + s_0\mathcal{O}_1 - (s_0\mathcal{O})_1,\\
s_2'\mathcal{O} &= s_2\mathcal{O} + s_0\mathcal{O}_2 - (s_0\mathcal{O})_2 + s_1\mathcal{O}_1 - (s_1'\mathcal{O})_1 .
\end{aligned} \tag{2.9}
$$

$$
d_1'[\mathcal{O}] = \big[s_1\mathcal{O} + s_0\mathcal{O}_1 - (s_0\mathcal{O})_1\big] = d_1[\mathcal{O}],\qquad [\mathcal{O}] \in \mathrm{BPS}_1, \tag{2.12}
$$

The filtered redefinition (2.8) identifies every $\mathrm{BPS}_r$.

Field redefinitions conjugate the differential. A coupling shift at $\hbar^n$ evaluates $d_n$ at the shifted coupling.
