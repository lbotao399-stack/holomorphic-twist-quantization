# 7 Every freedom at one loop, third core example

Vary $\sigma$ in the covariant gauge. The Konishi exchange tracks the counterterm and the class.

## 7.1 Where the gauge parameter enters the Feynman rules

In unshifted coordinates $S_{\mathrm{int}}(\xi_0)$, $Q_{\mathrm{BV}}$ and $\delta_{\mathrm{susy}}$ are independent of $\sigma$. Throughout, $[Q_{\mathrm{BV}}, Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)] = (-\nabla^2)\mathbf{1}_{\mathscr{E}}$. Equation (4.14) puts $\textcolor{#a3271f}{\sigma - 1}$ on $[\delta_{\mathrm{susy}}, Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)]$.

For $\sigma

The standard gauge-fermion shift fixes the letters. Three rules depend on $\sigma$ (Figure 7.1),

$$
\langle V_\mu{}^A(-k)\,D^B(k)\rangle_\sigma = \textcolor{#a3271f}{\sigma}\,\langle V_\mu{}^A(-k)\,D^B(k)\rangle_1,\qquad
\langle\mathfrak{c}^A(-k)\,D^\ddagger_B(k)\rangle_\sigma = \mathrm{i}\textcolor{#a3271f}{(1-\sigma)}\,\delta^A{}_B\,\mathcal{D}_{\varepsilon,L}(k), \tag{7.1}
$$

and a two-point insertion from $S_{\mathrm{susy}}^{(2)}$ gives $(1-\sigma)k^2\mathcal{D}_{\varepsilon,L}(k)^2$ times the unit $\mathfrak{c}$–$\lambda_+$ contraction.

![**Figure 7.1.** In coordinates $\Psi_1$, (7.1) gives (a) $\langle V_\mu D\rangle_\sigma$, (b) endpoint $D^\ddagger$ at $\sigma](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-fig-gf-sigma-lines.png)

> **Proposition 7.1** (The $\sigma$-dependent lines and the bulk counterterm).

Every $\sigma$-dependent graph contains $\sigma - 1$ (Figure 7.1). The graphs of $\mathcal{O}_\varepsilon[L]$, $S_{\mathrm{int},\varepsilon}[L]$ and (3.22) have degree at most six in $\sigma$.

The bulk power term satisfies $B_S^\sigma = B_S^1$. The log changes by $A_S^\sigma - A_S^1 = (Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})\Xi_\sigma$ with local $\Xi_\sigma$. Physical kinetic and Yukawa terms stay $\sigma$-independent. Finite breaking obeys $O_1^\sigma - O_1^1 = (Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})(F_1^\sigma - F_1^1)$ with $\{F_1^\sigma - F_1^1, \mathcal{X}\}_0 = 0$ on letters.

> *Proof.*

In (7.1) the first line is affine in $\sigma - 1$. The ghost line vanishes at $\sigma = 1$. Each loop line admits at most one insertion. Matter gauge fixing commutes with $\delta_{\mathrm{susy}}$.

The other $Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma) - Q^{\mathrm{GF}}_{\mathrm{std}}$ entries end on $\mathfrak{c}'^\ddagger$ or $B'^\ddagger$, absent from vertices and letters.

The record of the gauge family gives bulk bubbles with zero, one and two insertions.

Two proper times per insertion give at most six sides, hence $\log\frac{4}{3}$, $\log\frac{5}{4}$, $\log 2$ and $\log\frac{3}{2}$ (Lemma 3.8).

## 7.2 Third core example: the Konishi operator across the gauge family

Both outer $\mathcal{O}_{\mathrm{Kon},I}{}^J$ lines are matter. Only $k_2$ varies, through $\langle V_\mu D\rangle$ or $\langle\mathfrak{c} D^\ddagger\rangle$ (Figure 7.2).

![**Figure 7.2.** (a) $\langle V_\mu D\rangle$ pairs $D$ with $V_\mu$, giving $\kappa^{AB}(t_A)^N{}_I(t_B)^J{}_L$ times (7.2). (b) The cut ghost reaches $D^\ddagger$, which has no matter vertex.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-fig-gf-open-konishi.png)

> **Proposition 7.2** (The colour-open Konishi operator across $Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)$).

Let $(\mathfrak{g}, \mathcal{R}, W, \overline{W})$ be arbitrary and $\sigma \in [0,1]$.

At one loop:

(1) All $\sigma$-dependent terms of $\mathcal{O}_{\mathrm{Kon},I}{}^J$ are uncut exchange triangles (Figure 7.2(a)).

(2) the operator counterterm is, with no $1/\varepsilon$ part,

$$
\mathcal{O}_{\mathrm{Kon},I,1}^{\mathrm{CT},\sigma}{}^J - \mathcal{O}_{\mathrm{Kon},I,1}^{\mathrm{CT},1}{}^J = +\textcolor{#a3271f}{(1 - \sigma)}\,\frac{g^2\kappa^{AB}(t_A)^N{}_I(t_B)^J{}_L}{16\pi^2}\log(\varepsilon\mu^2)\,\bar{\phi}_N\hat{\psi}_+{}^L ; \tag{7.2}
$$

(3) On two fields the $\sigma$-parts vanish separately in $(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})$ of (7.2), in the bracket of $S_{\mathrm{int},1}^{\mathrm{CT},\sigma} - S_{\mathrm{int},1}^{\mathrm{CT},1}$ with $\mathcal{O}_{\mathrm{Kon},I}{}^J$, and in $(s_0\mathcal{O}_{\mathrm{Kon},I}{}^J)_1^{\mathrm{CT}}$.

(4) on the output $\mathfrak{c}\,\bar{\phi}\,\hat{\psi}_+$ the variation of (7.2) is

$$
\begin{aligned}s_0\big(\mathcal{O}_{\mathrm{Kon},I,1}^{\mathrm{CT},\sigma}{}^J - \mathcal{O}_{\mathrm{Kon},I,1}^{\mathrm{CT},1}{}^J\big)\Big|_{\mathfrak{c}\bar{\phi}\hat{\psi}} &= \textcolor{#a3271f}{(1 - \sigma)}\,\frac{g^2\kappa^{AB}(t_A)^N{}_I(t_B)^J{}_L}{16\pi^2}\log(\varepsilon\mu^2)\\&\quad\times\mathrm{i} g\,\mathfrak{c}^C\Big(\bar{\phi}_K(t_C)^K{}_N\hat{\psi}_+{}^L - \bar{\phi}_N(t_C)^L{}_K\hat{\psi}_+{}^K\Big),\end{aligned} \tag{7.3}
$$

The ghost spectator $\mathfrak{c}^C$ in (5.1) has the same exchange tensor since $\kappa^{AB}t_A\otimes t_B$ commutes with $t_C\otimes 1 + 1\otimes t_C$.

$$
s_0\big(\mathcal{O}_{\mathrm{Kon},I}{}^J\big) = \mathrm{i} g\,\mathfrak{c}^A\Big(\bar{\phi}_K(t_A)^K{}_I\hat{\psi}_+{}^J - \bar{\phi}_I(t_A)^J{}_K\hat{\psi}_+{}^K\Big) - \mathrm{i}\sqrt{2}\,\bar{\phi}_I\,\partial^J\overline{W}(\bar{\phi}). \tag{5.1}
$$

(5) On two fields $s_1^\sigma\mathcal{O}_{\mathrm{Kon},I}{}^J = s_1^1\mathcal{O}_{\mathrm{Kon},I}{}^J$ for all $\sigma$. At $s_1^\sigma - s_1^1 = (Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})U_\sigma$ the open-colour class is $\Theta_{\mathrm{std},I}{}^J$ with zero local transport $U_\sigma$.

> *Proof.*

*(1).*

The two matter legs $k_1, k_3$ fix every bubble. In a triangle $k_2$ carries $\sigma$.

A cut on $k_2$ leaves two matter lines.

A $k_1$ cut forces $\bar{\phi}^\ddagger\mathfrak{c}\,\bar{\phi}$. Its $\sigma$-dependent line $\langle\mathfrak{c} D^\ddagger\rangle$ ends on $D^\ddagger$, which lacks a matter vertex. Cutting $k_3$ gives the fermionic counterpart.

> **Auxiliary-antifield exchange.**

![The candidate $\mathfrak c$–$D^\ddagger$ exchange in Figure 7.2(b).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-exchange-forbidden.png)

$$
\begin{aligned}
I_1&=-\mathrm i g\,\mathfrak c^A\,\bar\phi_N(t_A)^N{}_I\bar\phi^{\ddagger I},\\
\left.\frac{\delta(-S_{\rm int})}{\delta D_B^\ddagger}\right|_{\rm cubic\ action}&=\mathrm i\xi^a(\sigma^\mu)_{a\dot b}\big[(\nabla_\mu-\partial_\mu)\bar\lambda^{\dot b}\big]^B-g C^B{}_{CD}\mathfrak c^C D^D.
\end{aligned}
$$

$$
\begin{aligned}\langle\mathfrak c^A(-k_2)D^\ddagger_B(k_2)\rangle_\sigma&=\mathrm i(1-\sigma)\delta^A{}_B\mathcal D_{\varepsilon,L}(k_2),\\
\left.\frac{\delta S_{\mathrm{int}}}{\delta D^\ddagger_B}\right|_{\text{one internal and one external matter field}}&=0,\qquad \mathcal A=0.\end{aligned}
$$

> Proof (continued).

*(2).*

Each matter vertex gives a generator. Tracing gives $+(1-\sigma)g^2/16\pi^2$ times the complete $\hat{\psi}_+$ (Lemma 5.1).

*(3).*

The $Q_{\mathrm{BV}} + \delta_{\mathrm{susy}}$-closed letters see the bulk log through the linear gauge variation $V^{\mu\ddagger}k_\mu\mathfrak{c}$. A two-field term in (5.1) requires a $\sigma$-dependent matter line.

$$
s_0\big(\mathcal{O}_{\mathrm{Kon},I}{}^J\big) = \mathrm{i} g\,\mathfrak{c}^A\Big(\bar{\phi}_K(t_A)^K{}_I\hat{\psi}_+{}^J - \bar{\phi}_I(t_A)^J{}_K\hat{\psi}_+{}^K\Big) - \mathrm{i}\sqrt{2}\,\bar{\phi}_I\,\partial^J\overline{W}(\bar{\phi}). \tag{5.1}
$$

*(4).*

Apply $s_0\bar{\phi}_N = \mathrm{i} g\mathfrak{c}^C\bar{\phi}_K(t_C)^K{}_N$ and $s_0\hat{\psi}_+{}^L = -\mathrm{i} g\mathfrak{c}^C(t_C)^L{}_K\hat{\psi}_+{}^K - \mathrm{i}\sqrt{2}\partial^L\overline{W}$ to (7.2).

$$
\mathcal{O}_{\mathrm{Kon},I,1}^{\mathrm{CT},\sigma}{}^J - \mathcal{O}_{\mathrm{Kon},I,1}^{\mathrm{CT},1}{}^J = +\textcolor{#a3271f}{(1 - \sigma)}\,\frac{g^2\kappa^{AB}(t_A)^N{}_I(t_B)^J{}_L}{16\pi^2}\log(\varepsilon\mu^2)\,\bar{\phi}_N\hat{\psi}_+{}^L ; \tag{7.2}
$$

*(5).*

Part (1) fixes the cuts. The finite bulk vertex (Proposition 7.1) contains no conjugate letter.

On $\mathfrak{gl}(2)$, $\mathcal{R} = \mathbf{2} \oplus \bar{\mathbf{2}} \oplus \mathbf{1}$ gives exchange tensor $\delta^J{}_I\delta^N{}_L$. Equation (7.2) matches the polynomial in $\sigma$ (record). Tracing gives $C_2(\mathbf{2}) = 2$ against $C_2(\mathrm{adj}) = 4$, hence Konishi factor $C_2(\mathcal{R})$.

## 7.3 Every pair across the family and the transport of $s_1$

On $\mathcal{X}\mathcal{Y}$, gauge dependence comes from mixed exchange, a ghost line $\langle\mathfrak{c} D^\ddagger\rangle$, or $S_{\mathrm{susy}}^{(2)}$ on that line.

An output proportional to $\mathcal{O}$ carries $\kappa^{AB}T_A^{(\mathcal{X})}T_B^{(\mathcal{Y})}$. On invariant pairs this is $-C_2$:

$$
\mathcal{O}_{1,\mathrm{div}}^{\mathrm{CT},\sigma} - \mathcal{O}_{1,\mathrm{div}}^{\mathrm{CT},1} = \frac{g^2}{16\pi^2}\log(\varepsilon\mu^2)\Big(\textcolor{#a3271f}{r_{\mathcal{X}\mathcal{Y}}(\sigma)}\,C_2\,\mathcal{X}\mathcal{Y} + \text{mixing}\Big), \tag{7.4}
$$

with $r_{\mathcal{X}\mathcal{Y}}(\sigma)$ in Table 7.1.

The ghost contributes $1 + \sigma$. Auxiliary exchange on scalars gives $\bar{\phi}\bar{\phi}$ two channels and $\hat{\psi}_+\hat{\psi}_+$ no gauge-dependent log. The Konishi Yukawa log (5.5) stays constant.

<table><tr><th>pair $\mathcal{X}\mathcal{Y}$</th><th style="text-align:center">$r_{\mathcal{X}\mathcal{Y}}(\sigma)$</th><th>lines of Figure 7.1</th><th style="text-align:center">extra $\sigma$-dependence from $W, \overline{W}$</th></tr><tr><td>$\mathfrak{c}\,\mathfrak{c}$</td><td style="text-align:center">$0$</td><td>–</td><td style="text-align:center">none</td></tr><tr><td>$\mathfrak{c}\,\bar{\phi}$</td><td style="text-align:center">$\textcolor{#a3271f}{(1 - \sigma)(1 + \sigma)}$</td><td>(a), (b)</td><td style="text-align:center">none</td></tr><tr><td>$\mathfrak{c}\,\hat{\psi}_+$</td><td style="text-align:center">$\textcolor{#a3271f}{(1 - \sigma)(1 + \sigma)}$</td><td>(a), (b)</td><td style="text-align:center">none</td></tr><tr><td>$\mathfrak{c}\,\hat{f}_{++}$</td><td style="text-align:center">$\textcolor{#a3271f}{(1 - \sigma)(1 + \sigma)}$ $+$ mixing</td><td>(a), (b), (c)</td><td style="text-align:center">none</td></tr><tr><td>$\bar{\phi}\,\bar{\phi}$</td><td style="text-align:center">$\textcolor{#a3271f}{2(1 - \sigma)}$</td><td>(a)</td><td style="text-align:center">none</td></tr><tr><td>$\bar{\phi}\,\hat{\psi}_+$</td><td style="text-align:center">$\textcolor{#a3271f}{1 - \sigma}$</td><td>(a)</td><td style="text-align:center">none</td></tr><tr><td>$\hat{\psi}_+\,\hat{\psi}_+$</td><td style="text-align:center">$0$</td><td>–</td><td style="text-align:center">none</td></tr><tr><td>$\hat{f}_{++}\,\bar{\phi}$</td><td style="text-align:center">$\textcolor{#a3271f}{1 - \sigma}$ $+$ mixing</td><td>(a)</td><td style="text-align:center">none</td></tr><tr><td>$\hat{f}_{++}\,\hat{\psi}_+$</td><td style="text-align:center">$0$</td><td>–</td><td style="text-align:center">none</td></tr><tr><td>$\hat{f}_{++}\,\hat{f}_{++}$</td><td style="text-align:center">$0$</td><td>–</td><td style="text-align:center">none</td></tr><tr><td>$\partial_{+\dot{+}}\mathfrak{c}\,\partial_{+\dot{-}}\mathfrak{c}$</td><td style="text-align:center">$\textcolor{#a3271f}{(1 - \sigma)(1 + \sigma)}$, class form</td><td>(a), (b), (c)</td><td style="text-align:center">none</td></tr><tr><td>$\partial_{+\dot{+}}\mathfrak{c}\,\mathfrak{c}$</td><td style="text-align:center">$\textcolor{#a3271f}{(1 - \sigma)(1 + \sigma)}$, class form</td><td>(a), (b), (c)</td><td style="text-align:center">none</td></tr><tr><td>$\partial_{+\dot{+}}\mathfrak{c}\,\bar{\phi}$</td><td style="text-align:center">$\frac{1}{2}\textcolor{#a3271f}{(1 - \sigma)(3 + \sigma)}$, class form</td><td>(a), (b), (c)</td><td style="text-align:center">none</td></tr><tr><td>$\partial_{+\dot{+}}\mathfrak{c}\,\hat{\psi}_+$</td><td style="text-align:center">$\frac{1}{2}\textcolor{#a3271f}{(1 - \sigma)(1 + \sigma)}$</td><td>(a), (b)</td><td style="text-align:center">none</td></tr><tr><td>$\partial_{+\dot{+}}\mathfrak{c}\,\hat{f}_{++}$</td><td style="text-align:center">$\frac{1}{2}\textcolor{#a3271f}{(1 - \sigma)(1 + \sigma)}$ $+$ mixing</td><td>(a), (b), (c)</td><td style="text-align:center">none</td></tr><tr><td>$\partial_{+\dot{+}}\bar{\phi}\,\hat{\psi}_+$</td><td style="text-align:center">$\frac{1}{2}\textcolor{#a3271f}{(1 - \sigma)}$</td><td>(a)</td><td style="text-align:center">none</td></tr><tr><td>$\bar{\phi}\,\partial_{+\dot{+}}\hat{\psi}_+$</td><td style="text-align:center">$\textcolor{#a3271f}{1 - \sigma}$ $+$ mixing</td><td>(a)</td><td style="text-align:center">none</td></tr></table>

**Table 7.1.**

Figure 7.1 gives the adjoint pair log (7.4) with tensor $\mathsf{T}_{\mathcal{X}\mathcal{Y}}$. Invariant pairs obey $-\mathsf{T}_{\mathcal{X}\mathcal{Y}} = C_2$.

In $Q_{\mathrm{BV}} + \delta_{\mathrm{susy}}$-cohomology the log has class $r_{\mathcal{X}\mathcal{Y}}(\sigma)$ times $\mathcal{O}$.

For every pair, $1/\varepsilon$ poles and one-field outputs are $\sigma$-independent. Derivative rows for $\bar{\phi}$ and $\hat{\psi}_+$ use $W = \overline{W} = 0$.

> **Theorem 7.3** ($\sigma$-transport of the one-loop supercharge).

In the adjoint benchmark, let $\mathcal{O}$ be a two-letter operator of Table 7.1 other than $\operatorname{tr}(\hat{f}_{++}\hat{f}_{++})$, with $W, \overline{W}$ arbitrary.

At $\log(\varepsilon\mu^2)$ and $1/\varepsilon$ the three counterterms satisfy (3.23) on two-field outputs. Their $\sigma$-dependent parts obey

$$
(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})\big(A_{\mathcal{O}}^\sigma - A_{\mathcal{O}}^1\big) - \big\{A_S^\sigma - A_S^1,\, \mathcal{O}\big\}_0 = A_{s_0\mathcal{O}}^\sigma - A_{s_0\mathcal{O}}^1 ; \tag{7.5}
$$

Local transport $s_1^\sigma\mathcal{O} - s_1^{\sigma'}\mathcal{O} = (Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})(U_\sigma\mathcal{O} - U_{\sigma'}\mathcal{O})$ is polynomial in $\sigma$, satisfies $U_1 = 0$ (Table 7.2), and vanishes without $\hat{f}_{++}$. The class of $s_1^\sigma\mathcal{O}$ is (6.3), independent of $\sigma$ and free of $\log\frac{3}{2}$, $\log\frac{4}{3}$, $\log\frac{5}{4}$.

> *Proof.*

The gauge homotopy conjugates $\hat{s}$ (§3.3), giving $s_1^\sigma - s_1^{\sigma'} = [s_0, U_\sigma - U_{\sigma'}] + \{\delta S_1^\sigma - \delta S_1^{\sigma'}, -\}_0$ at one loop.

Proposition 7.1 kills the letter derivation. On two-field outputs with $s_0\mathcal{O} = 0$, the commutator becomes $(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})U_\sigma\mathcal{O}$.

See record of the gauge family for the polynomials in $\sigma$. At $\sigma = 1$ apply Proposition 6.2.

<table><tr><th>pair</th><th>part</th><th>$U_\sigma\mathcal{O}$ (units $\frac{g^2}{16\pi^2}$, adjoint benchmark)</th></tr><tr><td>$\hat{f}_{++}\,\hat{\psi}_+$</td><td>rational</td><td>$\frac{\mathrm{i}}{6}\textcolor{#a3271f}{(\sigma - 1)}\,\operatorname{tr}((\partial_+{}^{\dot{a}}V_{+\dot{a}})\hat{\psi}_+)$</td></tr><tr><td>$\hat{f}_{++}\,\hat{\psi}_+$</td><td>$\log\frac{3}{2}$</td><td>$-\mathrm{i}\textcolor{#a3271f}{(\sigma - 1)}\,\operatorname{tr}((\partial_+{}^{\dot{a}}V_{+\dot{a}})\hat{\psi}_+)$</td></tr><tr><td>$\hat{f}_{++}\,\bar{\phi}$</td><td>rational</td><td>$-\frac{\mathrm{i}}{6}\textcolor{#a3271f}{(\sigma - 1)}\,\operatorname{tr}(V_{+\dot{a}}\partial_+{}^{\dot{a}}\bar{\phi}) - \frac{\mathrm{i}}{6}\textcolor{#a3271f}{(\sigma - 1)}\,\operatorname{tr}((\partial_+{}^{\dot{a}}V_{+\dot{a}})\bar{\phi})$</td></tr><tr><td>$\hat{f}_{++}\,\bar{\phi}$</td><td>$\log\frac{3}{2}$</td><td>$-\mathrm{i}\textcolor{#a3271f}{(\sigma - 1)}\,\operatorname{tr}(V_{+\dot{a}}\partial_+{}^{\dot{a}}\bar{\phi}) - \mathrm{i}\textcolor{#a3271f}{(\sigma - 1)}\,\operatorname{tr}((\partial_+{}^{\dot{a}}V_{+\dot{a}})\bar{\phi})$</td></tr><tr><td>$\partial_{+\dot{+}}\mathfrak{c}\,\hat{f}_{++}$</td><td>$\log\frac{3}{2}$</td><td>$\frac{\mathrm{i}}{2}\textcolor{#a3271f}{(\sigma - 1)}\,\operatorname{tr}((\partial_{+\dot{+}}V_{+\dot{a}})\partial_+{}^{\dot{a}}\mathfrak{c}) - \frac{\mathrm{i}}{6}\textcolor{#a3271f}{(\sigma - 1)(2\sigma + 5)}\,\operatorname{tr}(V_{+\dot{a}}\partial_+{}^{\dot{a}}\partial_{+\dot{+}}\mathfrak{c}) - \mathrm{i}\textcolor{#a3271f}{(\sigma - 1)}\,\operatorname{tr}((\partial_{+\dot{+}}V_{+\dot{a}})\bar{\lambda}^{\dot{a}}) - \mathrm{i}\textcolor{#a3271f}{(\sigma - 1)}\,\operatorname{tr}(V_{+\dot{a}}\partial_{+\dot{+}}\bar{\lambda}^{\dot{a}}) - \mathrm{i}\textcolor{#a3271f}{(\sigma - 1)}\,\operatorname{tr}((\partial_+{}^{\dot{a}}V_{+\dot{a}})\partial_{+\dot{+}}\mathfrak{c})$</td></tr><tr><td>$\partial_{+\dot{+}}\mathfrak{c}\,\hat{f}_{++}$</td><td>$\log\frac{4}{3}$</td><td>$-\frac{\mathrm{i}}{2}\textcolor{#a3271f}{(\sigma - 1)}\,\operatorname{tr}((\partial_{+\dot{+}}V_{+\dot{a}})\partial_+{}^{\dot{a}}\mathfrak{c}) + \frac{\mathrm{i}}{2}\textcolor{#a3271f}{(\sigma - 1)}\,\operatorname{tr}(V_{+\dot{a}}\partial_+{}^{\dot{a}}\partial_{+\dot{+}}\mathfrak{c}) + \mathrm{i}\textcolor{#a3271f}{(\sigma - 1)}\,\operatorname{tr}((\partial_{+\dot{+}}V_{+\dot{a}})\bar{\lambda}^{\dot{a}}) + \mathrm{i}\textcolor{#a3271f}{(\sigma - 1)}\,\operatorname{tr}(V_{+\dot{a}}\partial_{+\dot{+}}\bar{\lambda}^{\dot{a}}) + \frac{\mathrm{i}}{2}\textcolor{#a3271f}{(\sigma - 1)}\,\operatorname{tr}((\partial_+{}^{\dot{a}}V_{+\dot{a}})\partial_{+\dot{+}}\mathfrak{c})$</td></tr><tr><td>$\mathfrak{c}\,\hat{f}_{++}$</td><td>rational</td><td>$-\frac{\mathrm{i}}{6}\textcolor{#a3271f}{(\sigma - 1)(\sigma + 1)}\,\operatorname{tr}(V_{+\dot{a}}\partial_+{}^{\dot{a}}\mathfrak{c}) - \frac{\mathrm{i}}{3}\textcolor{#a3271f}{(\sigma - 1)(\sigma + 1)}\,\operatorname{tr}((\partial_+{}^{\dot{a}}V_{+\dot{a}})\mathfrak{c})$</td></tr><tr><td>$\mathfrak{c}\,\hat{f}_{++}$</td><td>$\log\frac{3}{2}$</td><td>$-\mathrm{i}\textcolor{#a3271f}{(\sigma - 1)(\sigma + 1)}\,\operatorname{tr}(V_{+\dot{a}}\partial_+{}^{\dot{a}}\mathfrak{c}) - 4\mathrm{i}\textcolor{#a3271f}{(\sigma - 1)}\,\operatorname{tr}(V_{+\dot{a}}\bar{\lambda}^{\dot{a}})$</td></tr><tr><td>$\mathfrak{c}\,\hat{f}_{++}$</td><td>$\log\frac{4}{3}$</td><td>$4\mathrm{i}\textcolor{#a3271f}{(\sigma - 1)}\,\operatorname{tr}(V_{+\dot{a}}\bar{\lambda}^{\dot{a}})$</td></tr></table>

**Table 7.2.**

Symmetrize $U_\sigma\mathcal{O}$ in Theorem 7.3. Gauge-independent $s_1\mathcal{O}$ gives $U_\sigma\mathcal{O} = 0$, including colour-open Konishi. For $\operatorname{tr}(\hat{f}_{++}\hat{f}_{++})$ the three-letter transport $U_\sigma$ on $s_0\mathcal{O}$ remains open.

Each transcendental part is itself a primitive. On $\partial_{+\dot{+}}\mathfrak{c}\,\hat{f}_{++}$ the rational primitive is local.

On $\operatorname{tr}(\hat{f}_{++}\hat{f}_{++})$ the cuts on $\mathcal{O}$ and $s_0\mathcal{O}$ vary with $\sigma$. Equation $(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})(s_1^\sigma\mathcal{O} - s_1^1\mathcal{O}) + (s_1^\sigma - s_1^1)(s_0\mathcal{O}) = 0$ holds. Transport requires $U_\sigma$ on $s_0\mathcal{O}$.

## 7.4 Operator counterterms, anomalous dimensions, complex representations and Abelian factors

In units $\frac{1}{16\pi^2}$ the order-$\hbar$ standard-gauge bulk counterterm has three parts,

$$
\begin{gathered}S^{\mathrm{CT}}_{\mathrm{int},1}(\varepsilon) = -A_S\log(\varepsilon\mu^2) + \frac{1}{\varepsilon}B_S - F_1,\\
A_S\big|_{\text{matter bilinear}} = (Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})\sum_{\substack{I\\\mathrm{flavours}}}\Big[\tfrac{1}{4}(\overline{W} W)^I{}_I\big(N_{\Phi^I} + N_{\bar{\Phi}_I}\big) + 2C_2(\mathcal{R}_I)\,g^2N_{\bar{\psi}_I}\Big],\end{gathered} \tag{7.6}
$$

The three parts are the mass $B_S \ni 2C_2(\mathcal{R})g^2\bar{\phi}_I\phi^I$, finite restoration $F_1 \ni -\frac{3}{2}C_2(\mathcal{R})g^2\partial_\mu\bar{\phi}_I\partial^\mu\phi^I$ and logarithmic field redefinition $N_\varphi := \varphi^\ddagger\varphi$.

$B_S$ and $F_1$ have no conjugate letter, hence $\{B_S, \mathcal{X}\}_0 = \{F_1, \mathcal{X}\}_0 = 0$. Equation (3.24) then holds pairwise with neither $1/\varepsilon$ nor $1/\varepsilon^2$.

In $Q^{\mathrm{GF}}_{\mathrm{split}}$ no two-letter operator needs a counterterm at one loop.

With $W \neq 0$ the operator logarithms are anomalous dimensions.

For the Konishi family $J_I := \bar{\phi}_I\hat{\psi}_+{}^I$ (no sum) and $(\overline{W} W)^I{}_J := \overline{W}^{IKL}W_{JKL}$, in units of $\frac{1}{16\pi^2}$,

$$
\begin{gathered}\gamma(J_I) = (\overline{W} W)^I{}_I\,J_I + 2\sum_{\substack{K,L\\\mathrm{flavours}}}\overline{W}^{IKL}W_{IKL}\,J_K,\qquad
\gamma\big(\mathcal{O}_{\mathrm{Kon}}\big) = 6\sum_{\substack{I\\\mathrm{flavours}}}\gamma_I\,J_I,\\
\gamma(\bar{\phi}_I\bar{\phi}_J) = \gamma(\hat{\psi}_+{}^I\hat{\psi}_+{}^J) = \gamma_I + \gamma_J,\end{gathered} \tag{7.7}
$$

with $\gamma_I = \frac{1}{2}(\overline{W} W)^I{}_I$ the Yukawa part of the anomalous dimension of $\phi^I$.

For three adjoints at $\gamma_\Phi = 0$, the gauge term fixes the Yukawa term, giving $\gamma_{\mathcal{K}} = \frac{3g^2N}{4\pi^2}$ [24, 19, 20] (§9). In $Q^{\mathrm{GF}}_{\mathrm{std}}$ the $g^2$ gauge term vanishes [23].

> **Example 7.4** (A complex representation with a superpotential).

Take $\mathfrak{g} = \mathfrak{u}(2)$ with $\mathcal{R} = \mathbf{2}\oplus\bar{\mathbf{2}}\oplus\mathbf{1}$ (quark $Q$, antiquark $\tilde{Q}$, singlet $S$), $W = yS\tilde{Q}Q + \frac{y}{3}S^3$ and $\overline{W} = W^\dagger$, with partial Konishi currents $K_Q, K_{\tilde{Q}}, K_S$ and baryon current $B = K_Q - K_{\tilde{Q}}$.

Both gauges give (6.3). In $Q^{\mathrm{GF}}_{\mathrm{std}}$, $W$ enters through (6.13), which is exact. Vertex and field logs have ratio $2:1$, giving $6$ in (7.7) (Table 7.3). Baryons obey $\gamma = 0$. Chiral-ring vertex logs vanish.

Partial currents require $s^{(1)}(A_1)$ in (3.24), the Abelian gaugino derivative.

Records: complex representations.

<table><tr><th>operator</th><th>basis</th><th style="text-align:center">vertex $A_{\mathcal{O}}$</th><th style="text-align:center">field part</th><th style="text-align:center">$\gamma$ (one loop)</th><th style="text-align:center">superspace (7.7)</th></tr><tr><td>$K_Q$</td><td>$(K_Q, K_{\tilde{Q}}, K_S)$</td><td style="text-align:center">$(0, 2, 4)$</td><td style="text-align:center">$(2, 0, 0)$</td><td style="text-align:center">$(2, 2, 4)$</td><td style="text-align:center">$(2, 2, 4)$</td></tr><tr><td>$K_{\tilde{Q}}$</td><td>$(K_Q, K_{\tilde{Q}}, K_S)$</td><td style="text-align:center">$(2, 0, 4)$</td><td style="text-align:center">$(0, 2, 0)$</td><td style="text-align:center">$(2, 2, 4)$</td><td style="text-align:center">$(2, 2, 4)$</td></tr><tr><td>$K_S$</td><td>$(K_Q, K_{\tilde{Q}}, K_S)$</td><td style="text-align:center">$(2, 2, 8)$</td><td style="text-align:center">$(0, 0, 8)$</td><td style="text-align:center">$(2, 2, 16)$</td><td style="text-align:center">$(2, 2, 16)$</td></tr><tr><td>$K$</td><td>$(K_Q, K_{\tilde{Q}}, K_S)$</td><td style="text-align:center">$(4, 4, 16)$</td><td style="text-align:center">$(2, 2, 8)$</td><td style="text-align:center">$(6, 6, 24)$</td><td style="text-align:center">$3(\overline{W} W)^I{}_I J_I$</td></tr><tr><td>$B = K_Q - K_{\tilde{Q}}$</td><td>$(K_Q, K_{\tilde{Q}}, K_S)$</td><td style="text-align:center">$(-2, 2, 0)$</td><td style="text-align:center">$(2, -2, 0)$</td><td style="text-align:center">$0$</td><td style="text-align:center">$0$</td></tr><tr><td>$\bar{\phi}_Q\cdot\bar{\phi}_{\tilde{Q}}$</td><td>$(\bar{\phi}_Q\cdot\bar{\phi}_{\tilde{Q}}, \bar{\phi}_S^2)$</td><td style="text-align:center">$0$</td><td style="text-align:center">$(2, 0)$</td><td style="text-align:center">$2 = \gamma_Q + \gamma_{\tilde{Q}}$</td><td style="text-align:center">$2$</td></tr><tr><td>$\bar{\phi}_S^2$</td><td>$(\bar{\phi}_Q\cdot\bar{\phi}_{\tilde{Q}}, \bar{\phi}_S^2)$</td><td style="text-align:center">$0$</td><td style="text-align:center">$(0, 8)$</td><td style="text-align:center">$8 = 2\gamma_S$</td><td style="text-align:center">$8$</td></tr><tr><td>$\hat{\psi}_+{}^Q\cdot\hat{\psi}_+{}^{\tilde{Q}}$</td><td>itself</td><td style="text-align:center">$0$</td><td style="text-align:center">$2$</td><td style="text-align:center">$2 = \gamma_Q + \gamma_{\tilde{Q}}$</td><td style="text-align:center">$2$</td></tr></table>

**Table 7.3.**

Operator logs for $W \neq 0$ in $Q^{\mathrm{GF}}_{\mathrm{std}}$, in units $\frac{|y|^2}{16\pi^2}$. For $\mathfrak{u}(2)$ take $\mathcal{R} = \mathbf{2}\oplus\bar{\mathbf{2}}\oplus\mathbf{1}$, $\gamma_Q = \gamma_{\tilde{Q}} = |y|^2$ and $\gamma_S = 4|y|^2$. Compare the sum $\gamma$ with (7.7).

Equation (3.24) includes $s^{(1)}(A_1)$ on $K_Q$, $K_{\tilde{Q}}$ and $B$. The $1/\varepsilon$ pole vanishes. Baryon has $\gamma = 0$.

With FI term $\zeta_a\int D^a$ and Abelian factors, $Q^{\mathrm{GF}}_{\mathrm{std}}$ has zero $D$, $D^\ddagger$ rows at zero momentum. Since $C^a{}_{BC} = 0$, the $D^a$–$\lambda^{\ddagger +}{}_a$ contact has no vertex.

Thus $S_{\mathrm{int},\zeta}[L] = S_{\mathrm{int}}[L] + \zeta_a\int\mathrm{d}^4x\,D^a$. Neither the counterterms nor $\hat{s}$ and $s_n$ depend on $\zeta$.

An FI counterterm cancels the scalar tadpole $g\operatorname{tr}_\mathcal{R}(t_a)\frac{1}{16\pi^2}(\frac{1}{\varepsilon} - \frac{1}{L})\int D^a$.

> **Abelian auxiliary tadpole.**

![Scalar tadpole with one external Abelian auxiliary field at zero momentum.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-fi-tadpole.png)

$$
gD^A(t_A)^I{}_J\,\delta^J{}_I=gD^A\operatorname{tr}_{\mathcal R}(t_A),\qquad \mathcal D_{\varepsilon,L}(q)=\int_\varepsilon^L\!\mathrm dt\,\mathrm e^{-tq^2}.
$$

$$
\begin{aligned}\mathcal A&=g\operatorname{tr}_{\mathcal R}(t_A)\int\!\mathrm d^4x\,D^A(x)\int_\varepsilon^L\!\mathrm dt\int\!\frac{\mathrm d^4q}{(2\pi)^4}\mathrm e^{-tq^2}\\
&=\frac{g\operatorname{tr}_{\mathcal R}(t_A)}{16\pi^2}\int\!\mathrm d^4x\,D^A(x)\int_\varepsilon^L\frac{\mathrm dt}{t^2}\\
&=\frac{g\operatorname{tr}_{\mathcal R}(t_A)}{16\pi^2}(\varepsilon^{-1}-L^{-1})\int\!\mathrm d^4x\,D^A(x).\end{aligned}
$$

Records: Abelian factors.

## 7.5 Changes of scheme act as redefinitions

A change of prescription acts by local redefinitions.

> **Background Card: The Stückelberg–Petermann group [ZK:21-bv-paqft]**

Causal renormalization fixes counterterms away from coincident points [16, 2, 15].

The group $\mathscr{R}$ consists of local maps $Z(\mathcal{V}) = \mathcal{V} + \mathcal{O}(\hbar)$ with $Z(0) = 0$. Two prescriptions determine a unique $Z \in \mathscr{R}$ satisfying $\widetilde{\mathcal{S}}_L = \mathcal{S}_L\circ Z$.

For a source with $J^2 = 0$, $Z(\mathcal{V} + J\mathcal{O}) = Z(\mathcal{V}) + J\,dZ_{\mathcal{V}}(\mathcal{O})$, with $dZ_{\mathcal{V}} = \operatorname{id} + \mathcal{O}(\hbar)$ local, linear and invertible.

At fixed bulk interaction $\widetilde{\mathcal{O}}_{\widetilde{R}}[L] = (dZ_{S_{\mathrm{int}}}(\mathcal{O}))_R[L]$ is the heat-kernel form of (2.8).

Proposition 3.5 gives $\widetilde{\hat{s}} = (dZ_{S_{\mathrm{int}}})^{-1}\,\hat{s}\,dZ_{S_{\mathrm{int}}}$. The map is the identity at $\hbar^0$ and identifies all $(\mathrm{BPS}_r, d_r)$.

A finite restoring counterterm shifts the action, $Z(S) \neq S$. Gauge homotopies act by filtered maps.

A renormalized BV canonical transformation $T = T_0 + \hbar T_1 + \cdots$ is a filtered linear isomorphism of $\mathcal{F}[[\hbar]]$ satisfying $\hat{s}'T = T\hat{s}$ with $T_0$ multiplicative. Allow a closed action shift $\hbar\,\delta S_1 + \mathcal{O}(\hbar^2)$.

Prescriptions give $\widetilde{s}_1\mathcal{O} = s_1\mathcal{O} + \{\delta S_1, \mathcal{O}\} + s\mathcal{O}_1 - (s\mathcal{O})_1$, classical canonical transformations $T_0 = \mathrm{e}^{\{\Psi, -\}}$, and gauge homotopies $T_0 = \operatorname{id}$.

The one-letter derivation cancels in the bracket $\langle\mathcal{X}, \mathcal{Y}\rangle_1 := s_1(\mathcal{X}\mathcal{Y}) - (s_1\mathcal{X})\mathcal{Y} - (-1)^{|\mathcal{X}|}\mathcal{X}(s_1\mathcal{Y})$ of $s_1$.

> **Theorem 7.5** (Transformation law of the one-loop Koszul bracket).

For a renormalized BV canonical transformation $T$ and $K_{T_1}(\mathcal{X},\mathcal{Y}) = T_1(\mathcal{X}\mathcal{Y}) - T_1(\mathcal{X})\,T_0(\mathcal{Y}) - T_0(\mathcal{X})\,T_1(\mathcal{Y})$, for all $\mathcal{X}, \mathcal{Y} \in \mathcal{F}$,

$$
\langle T_0\mathcal{X},\, T_0\mathcal{Y}\rangle'_1 = T_0\langle\mathcal{X}, \mathcal{Y}\rangle_1 - \big(s'K_{T_1}(\mathcal{X},\mathcal{Y}) - K_{T_1}(s\mathcal{X},\mathcal{Y}) - (-1)^{|\mathcal{X}|}K_{T_1}(\mathcal{X},s\mathcal{Y})\big), \tag{7.8}
$$

and on $\mathrm{BPS}_1$ the one-loop differentials obey $d'_1[T_0] = [T_0]\,d_1$; an action shift $\delta S_1$ adds the derivation $[\{\delta S_1, -\}]$ of $\mathrm{BPS}_1$.

> *Proof.*

At orders $\hbar^0$ and $\hbar^1$, $\hat{s}'T = T\hat{s}$ reads

$$
s'T_0 = T_0s,\qquad s'_1T_0 + s'T_1 = T_0s_1 + T_1s .
$$

Insert the second relation into $\langle T_0\mathcal{X}, T_0\mathcal{Y}\rangle'_1$ for $\mathcal{X}\mathcal{Y}$, $\mathcal{X}$ and $\mathcal{Y}$.

Multiplicativity of $T_0$ gives $T_0\langle\mathcal{X},\mathcal{Y}\rangle_1$ from $T_0s_1$. Leibniz for $s$, $s'$ cancels mixed terms of $T_1s$ and $-s'T_1$, leaving $K_{T_1}(s\mathcal{X},\mathcal{Y}) + (-1)^{|\mathcal{X}|}K_{T_1}(\mathcal{X},s\mathcal{Y})$ and $-s'K_{T_1}(\mathcal{X},\mathcal{Y})$.

On $s\mathcal{X} = 0$ the first relation gives $s'_1T_0\mathcal{X} = T_0s_1\mathcal{X} - s'(T_1\mathcal{X})$. A closed $\delta S_1$ contributes $\{\delta S_1, -\}$, a derivation commuting with $s$.

At matched couplings $\delta S_1 = sF_1$ makes $\{\delta S_1, -\}$ an $s$-commutator on $\mathrm{BPS}_1$. Thus $d_1$ equals the pairwise brackets (6.3).

> The open-colour standard-gauge Konishi log $\log\frac{3}{2}$ belongs to the exact gauge difference $(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})\mathcal{H}_{\mathrm{Kon},I}{}^J$. Along the covariant path (7.2) varies, leaving two-field $s_1$ fixed.

$$
\mathcal{O}_{\mathrm{Kon},I,1}^{\mathrm{CT},\sigma}{}^J - \mathcal{O}_{\mathrm{Kon},I,1}^{\mathrm{CT},1}{}^J = +\textcolor{#a3271f}{(1 - \sigma)}\,\frac{g^2\kappa^{AB}(t_A)^N{}_I(t_B)^J{}_L}{16\pi^2}\log(\varepsilon\mu^2)\,\bar{\phi}_N\hat{\psi}_+{}^L ; \tag{7.2}
$$

Contracted on the Konishi current, the class

$$
\langle\bar{\phi}_I, \hat{\psi}_+{}^I\rangle_1 = \frac{\mathrm{i}\sqrt{2}\,g^2}{16\pi^2}\,T(\mathcal{R})\,\kappa_{CD}\bar{\lambda}_{\dot{a}}{}^C\bar{\lambda}^{\dot{a}D},\qquad \operatorname{tr}_\mathcal{R}(t_At_B) = T(\mathcal{R})\kappa_{AB}, \tag{7.9}
$$

is regulator-, scheme- and gauge-independent [11]. Action counterterms act on $s_1$ by a one-letter contact derivation up to conjugation (Paper III [27], Supplementary Proposition S.1.2 and foundations chapter).
