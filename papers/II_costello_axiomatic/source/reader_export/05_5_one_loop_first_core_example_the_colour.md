# 5 One loop, first core example: the colour-open Konishi operator

> Apply (3.22) to the Konishi bilinear along the gauge path of §4.

$$
s_1\mathcal{O}
= \lim_{\varepsilon\to 0^+}\Bigg[\sum_{\substack{\Gamma\\\mathrm{one\text{-}loop\ graphs}}}\;\sum_{\substack{c\in\mathrm{loop}(\Gamma)\\\mathrm{cut\ lines}}}\mathcal{I}_{\Gamma,c}\big(\check{K}_\varepsilon;\,P(\varepsilon,L)\big)
+ s_0\big(\mathcal{O}_1^{\mathrm{CT}}(\varepsilon)\big) + \big\{S_{\mathrm{int},1}^{\mathrm{CT}}(\varepsilon),\, \mathcal{O}\big\}_0 - \big(s_0\mathcal{O}\big)_1^{\mathrm{CT}}(\varepsilon)\Bigg]. \tag{3.22}
$$

Fix a compact Lie algebra $\mathfrak{g}$, finite-dimensional unitary representation $\mathcal{R}$ and renormalizable superpotentials $(W, \overline{W})$.

Apply §3.4 to the action of §4 with free differential $Q_{\mathrm{BV}} + \delta_{\mathrm{susy}}$ and classical variation $s_0 = Q_{\mathrm{BV}} + \delta_{\mathrm{susy}} + \{S_{\mathrm{int}}, -\}_0$.

With open matter indices and general superpotential, take the Konishi bilinear

$$
\mathcal{O}_{\mathrm{Kon},I}{}^J(x) := \bar{\phi}_I(x)\,\hat{\psi}_+{}^J(x) = \bar{\phi}_I(x)\Big(\psi_+{}^J(x) - \mathrm{i}\sqrt{2}\,\bar{F}^{\ddagger J}(x)\Big)\qquad\big(I, J \in \{1,\dots,\dim\mathcal{R}\}\big),
$$

whose trace $\mathcal{O}_{\mathrm{Kon}} := \mathcal{O}_{\mathrm{Kon},I}{}^I = \bar{\phi}_I\hat{\psi}_+{}^I$ is the gauge-invariant lowest component of the Konishi superfield.

The two variations $s_0\bar{\phi}_I = \mathrm{i} g\mathfrak{c}^A\bar{\phi}_K(t_A)^K{}_I$ and $s_0\hat{\psi}_+{}^J = -\mathrm{i} g\mathfrak{c}^A(t_A)^J{}_K\hat{\psi}_+{}^K - \mathrm{i}\sqrt{2}\,\partial^J\overline{W}(\bar{\phi})$ in (4.7) give

$$
s_0\big(\mathcal{O}_{\mathrm{Kon},I}{}^J\big) = \mathrm{i} g\,\mathfrak{c}^A\Big(\bar{\phi}_K(t_A)^K{}_I\hat{\psi}_+{}^J - \bar{\phi}_I(t_A)^J{}_K\hat{\psi}_+{}^K\Big) - \mathrm{i}\sqrt{2}\,\bar{\phi}_I\,\partial^J\overline{W}(\bar{\phi}). \tag{5.1}
$$

> The path from $\bar{\phi}_I$ to $\hat{\psi}_+{}^J$ carries $(t_C)^K{}_I(t_E)^J{}_K = (t_Et_C)^J{}_I$. In standard gauge the $\log\frac{3}{2}$ terms multiply $[t_E, t_C]^J{}_I$ and $W_{ILM}\overline{W}^{JMN}$ and are $(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})$-exact. The three counterterms of Lemma 3.7 cancel by (3.23).

$$
(s_0\mathcal{O})_{1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon) - s_0\big(\mathcal{O}_{1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon)\big) - \big\{S_{\mathrm{int},1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon),\, \mathcal{O}\big\}_0
  = \operatorname{div}_{\varepsilon\to 0^+}\sum_{\substack{\Gamma,c\\\mathrm{cut\ graphs}}}\mathcal{I}_{\Gamma,c}\big(\check{K}_\varepsilon;\,P(\varepsilon,L)\big). \tag{3.23}
$$

No letter contains a conjugate field–antifield pair, hence $\Delta_\varepsilon\mathcal{O}$ vanishes. Compact reductive $\mathfrak{g}$ gives a vanishing bulk $\Delta_\varepsilon S_{\mathrm{int}}$ (§3.4).

> A finite counterterm $\delta\mathcal{O}_1$ adds $s_0\delta\mathcal{O}_1$. On gauge-invariant operators the soldering relation (4.8) replaces $\partial_{+\dot{a}}\mathfrak{c}^A$ by $-2\bar{\lambda}_{\dot{a}}{}^A$, giving

$$
(s_{\mathrm{BRST}} + Q_-)V_{+\dot{a}}{}^A = -(\nabla_{+\dot{a}}\mathfrak{c})^A - 2\,\bar{\lambda}_{\dot{a}}{}^A,\qquad
Q_- V_{-\dot{a}}{}^A = 0, \tag{4.8}
$$

$$
\widetilde{s}_1\mathcal{O} := s_1\mathcal{O} + s_0\,\delta\mathcal{O}_1,
\qquad
Q_1\mathcal{O} = \widetilde{s}_1\mathcal{O}\big|_{\mathfrak{c} = \varphi^\ddagger = 0}\quad\text{modulo equations of motion}, \tag{5.2}
$$

Set external antifields to zero only after evaluating $s_1\mathcal{O}$.

## 5.1 The counterterms of the Konishi operator

> In (3.22) evaluate the three counterterms on $\mathcal{O}_{\mathrm{Kon},I}{}^J$ along $Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)$ for $\sigma \in [0,1]$, then along $t \in [0,1]$. Use superpotential tensors $W_{ILM} := \partial_I\partial_L\partial_M W$, $\overline{W}^{JMN} := \partial^J\partial^M\partial^N\overline{W}$.

$$
s_1\mathcal{O}
= \lim_{\varepsilon\to 0^+}\Bigg[\sum_{\substack{\Gamma\\\mathrm{one\text{-}loop\ graphs}}}\;\sum_{\substack{c\in\mathrm{loop}(\Gamma)\\\mathrm{cut\ lines}}}\mathcal{I}_{\Gamma,c}\big(\check{K}_\varepsilon;\,P(\varepsilon,L)\big)
+ s_0\big(\mathcal{O}_1^{\mathrm{CT}}(\varepsilon)\big) + \big\{S_{\mathrm{int},1}^{\mathrm{CT}}(\varepsilon),\, \mathcal{O}\big\}_0 - \big(s_0\mathcal{O}\big)_1^{\mathrm{CT}}(\varepsilon)\Bigg]. \tag{3.22}
$$

On $\mathcal{O}_{\mathrm{Kon},I}{}^J$ the uncut triangles exchange $P_\sigma(V_\mu, V_\nu)$ or $P_\sigma(V_\mu, D)$ at $t = 0$, or join Yukawa vertices $W_{ILM}\phi^I\psi_-{}^M\psi_+{}^L$, $\frac{1}{2}\overline{W}^{JMN}\bar{\phi}_N\bar{\psi}_{\dot{a}M}\bar{\psi}^{\dot{a}}{}_J$ of (4.3) through

$$
\langle\phi\bar{\phi}\rangle_t = \textcolor{#a3271f}{(1-t)}\mathcal{D}_{\varepsilon,L},\qquad
\langle\psi_-(-q)\bar{\psi}_{\dot{a}}(q)\rangle_t = -\mathrm{i}\textcolor{#a3271f}{(1-t)}q_{-\dot{a}}\mathcal{D}_{\varepsilon,L}(q),\qquad
\langle\bar{\psi}^{\dot{a}}(-q)\hat{\psi}_+(q)\rangle_t = -\mathrm{i} q_+{}^{\dot{a}}\mathcal{D}_{\varepsilon,L}(q).
$$

On a plane wave $\partial_{a\dot{a}}$ acts by $q_{a\dot{a}} = \mathrm{i}(\sigma^\mu)_{a\dot{a}}q_\mu$ (Appendix A).

$$
\begin{gathered}
q_{+\dot{a}}\,q_-{}^{\dot{a}} = +q^2 = -\,q_{-\dot{a}}\,q_+{}^{\dot{a}},\qquad
(\sigma^\mu)_{a\dot{a}}(\sigma_\mu)_{b\dot{b}} = -2\,\varepsilon_{ab}\,\varepsilon_{\dot{a}\dot{b}},\\
\int_{\mathbb{R}^4}\frac{\mathrm{d}^4q}{(2\pi)^4}\,q^2\,\mathcal{D}_{\varepsilon,L}(q)^3 = -\frac{1}{16\pi^2}\log(\varepsilon\mu^2) + \mathcal{O}(1),
\end{gathered} \tag{5.3}
$$

The first identity is $-\nabla^2 = \partial_{+\dot{a}}\partial_-{}^{\dot{a}}$ on a plane wave[5].

The counterterm cancels the $\varepsilon$ dependence in $\log\frac{L}{\varepsilon} = \log(L\mu^2) - \log(\varepsilon\mu^2)$.

$$
\begin{aligned}\int\frac{\mathrm d^4 q}{(2\pi)^4}\,q^2\mathcal D_{\varepsilon,L}(q)^3&=\frac1{16\pi^2}\int_0^\infty\frac{\mathrm ds}{s}(\mathrm e^{-\varepsilon s}-\mathrm e^{-Ls})^3\\
&=\frac1{16\pi^2}\log\frac{L(2\varepsilon+L)^3}{\varepsilon(\varepsilon+2L)^3},\qquad s=q^2.\end{aligned}
$$

> **Uncut gluon exchange.**

![Gluon exchange on the colour-open Konishi insertion.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-exchange-gluon.png)

At $p_1=p_2=0$ each line carries $q$. Differentiate $-S_{\rm int}$ barred fermion first.

$$
\begin{aligned}
I_1&=\left.g(t_A)^N{}_I(p_\phi-p_{\bar\phi})_\mu\right|_{p_1=0}=-g(t_A)^N{}_I q_\mu,\qquad I_2=+g(t_B)^J{}_L\,(\bar\sigma^\nu)^{\dot a b},\\
P_{\phi\bar\phi}&=\mathcal D_{\varepsilon,L}(q),\qquad P_{\hat\psi_+\bar\psi_{\dot a}}=-\mathrm i q_{+\dot a}\mathcal D_{\varepsilon,L}(q),\qquad P_\sigma=\kappa^{AB}\delta_{\mu\nu}\mathcal D_{\varepsilon,L}(q),\\
\mathcal A\big|_{p_1=p_2=0}&=-g^2\kappa^{AB}(t_A)^N{}_I(t_B)^J{}_L\,\bar\phi_N\hat\psi_+{}^L\,\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,q_\mu q_\rho(\sigma^\rho\bar\sigma^\mu)_+{}^+\,\mathcal D_{\varepsilon,L}(q)^3.
\end{aligned}
$$

$$
\begin{aligned}
\mathcal A\big|_{p_1=p_2=0}&=+\,g^2\kappa^{AB}(t_A)^N{}_I(t_B)^J{}_L\bar\phi_N\hat\psi_+{}^L\;\int\frac{\mathrm d^4q}{(2\pi)^4}\,q^2\mathcal D_{\varepsilon,L}(q)^3,\\
\mathcal O_{\mathrm{Kon},I,1,\mathrm{div}}^{\mathrm{CT}}{}^J\big|_{\text{gluon}}&=+\,\frac{\log(\varepsilon\mu^2)}{16\pi^2}\,g^2\kappa^{AB}(t_A)^N{}_I(t_B)^J{}_L\bar\phi_N\hat\psi_+{}^L.
\end{aligned}
$$

> **Uncut mixed exchange.**

![Mixed gluon–auxiliary exchange on the colour-open Konishi insertion.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-exchange-mixed.png)

At $p_1=p_2=0$ each line carries $q$. Differentiate $-S_{\rm int}$ barred fermion first.

$$
\begin{aligned}
I_1&=-g(t_A)^N{}_I,\qquad I_2=+g(t_B)^J{}_L\,(\bar\sigma^\nu)^{\dot a b},\\
P_{\phi\bar\phi}&=\mathcal D_{\varepsilon,L}(q),\qquad P_{\hat\psi_+\bar\psi_{\dot a}}=-\mathrm i q_{+\dot a}\mathcal D_{\varepsilon,L}(q),\qquad P_\sigma=-\sigma\kappa^{AB}q_\nu\mathcal D_{\varepsilon,L}(q),\\
\mathcal A\big|_{p_1=p_2=0}&=+\sigma g^2\kappa^{AB}(t_A)^N{}_I(t_B)^J{}_L\,\bar\phi_N\hat\psi_+{}^L\,\int\!\frac{\mathrm d^4q}{(2\pi)^4}\,q_\mu q_\rho(\sigma^\rho\bar\sigma^\mu)_+{}^+\,\mathcal D_{\varepsilon,L}(q)^3.
\end{aligned}
$$

$$
\begin{aligned}
\mathcal A\big|_{p_1=p_2=0}&=-\sigma\,g^2\kappa^{AB}(t_A)^N{}_I(t_B)^J{}_L\bar\phi_N\hat\psi_+{}^L\;\int\frac{\mathrm d^4q}{(2\pi)^4}\,q^2\mathcal D_{\varepsilon,L}(q)^3,\\
\mathcal O_{\mathrm{Kon},I,1,\mathrm{div}}^{\mathrm{CT}}{}^J\big|_{\text{mixed}}&=-\sigma\,\frac{\log(\varepsilon\mu^2)}{16\pi^2}\,g^2\kappa^{AB}(t_A)^N{}_I(t_B)^J{}_L\bar\phi_N\hat\psi_+{}^L.
\end{aligned}
$$

> **Uncut Yukawa exchange.**

![Yukawa exchange on the colour-open Konishi insertion.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-exchange-yukawa.png)

Two barred-fermion contractions cancel $1/2$. Fermion order supplies the minus sign.

$$
\begin{aligned}
I_1&=-W_{ILM}\phi^I\psi_-{}^M\psi_+{}^L,\qquad I_2=-\tfrac12\overline W^{JMN}\bar\phi_N\bar\psi_{\dot a M}\bar\psi^{\dot a}{}_J,\\
\mathcal A\big|_{p_1=p_2=0}&=-\big(2\cdot\tfrac12\big)W_{ILM}\overline W^{JMN}\bar\phi_N\psi_+{}^L\, \int\!\frac{\mathrm d^4q}{(2\pi)^4}\\
&\ \times\big[(1-t)\mathcal D_{\varepsilon,L}(q)\big]\big[-\mathrm i(1-t)q_{-\dot a}\mathcal D_{\varepsilon,L}(q)\big]\big[-\mathrm i q_+{}^{\dot a}\mathcal D_{\varepsilon,L}(q)\big].
\end{aligned}
$$

$$
\begin{aligned}
\mathcal A\big|_{p_1=p_2=0}&=-(1-t)^2\,W_{ILM}\overline W^{JMN}\bar\phi_N\psi_+{}^L\;\int\frac{\mathrm d^4q}{(2\pi)^4}\,q^2\mathcal D_{\varepsilon,L}(q)^3,\\
\mathcal O_{\mathrm{Kon},I,1,\mathrm{div}}^{\mathrm{CT}}{}^J\big|_{\text{yukawa}}&=-(1-t)^2\,\frac{\log(\varepsilon\mu^2)}{16\pi^2}\,W_{ILM}\overline W^{JMN}\bar\phi_N\psi_+{}^L.
\end{aligned}
$$

Combining the exchanges gives

$$
\begin{aligned}
\mathcal{O}_{\mathrm{Kon},I,1,\mathrm{div}}^{\mathrm{CT},\sigma,t}{}^J(\varepsilon) &= +\textcolor{#a3271f}{(1 - \sigma)}\frac{g^2\kappa^{AB}(t_A)^N{}_I(t_B)^J{}_L}{16\pi^2}\log(\varepsilon\mu^2)\,\bar{\phi}_N\hat{\psi}_+{}^L\\
&\quad - \frac{\textcolor{#a3271f}{(1 - t)^2}}{16\pi^2}\log(\varepsilon\mu^2)\,W_{ILM}\overline{W}^{JMN}\,\bar{\phi}_N\psi_+{}^L,\\
S_{\mathrm{int},1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon)\Big|_{F\bar{F}} &= -\frac{\textcolor{#a3271f}{(1 - t)^2}}{32\pi^2}\log(\varepsilon\mu^2)\,W_{LMN}\overline{W}^{KMN}\!\int_{\mathbb{R}^4}\mathrm{d}^4x\,F^L\bar{F}_K,\\
\big(s_0\mathcal{O}_{\mathrm{Kon},I}{}^J\big)_{1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon)\Big|_{W\overline{W}} &= -\frac{\mathrm{i}\sqrt{2}\,\textcolor{#a3271f}{(1 - t)^2}}{16\pi^2}\log(\varepsilon\mu^2)\Big(W_{ILM}\overline{W}^{JMN}\,\bar{\phi}_NF^L + \tfrac{1}{2}W_{LMN}\overline{W}^{JMN}\,\bar{\phi}_IF^L\Big).
\end{aligned} \tag{5.4}
$$

> At $\sigma = 1$ the gauge divergence vanishes along $(t, t') \in [0,1]^2$. The two Yukawa tensors cancel separately in (3.23). Substituting $(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})\psi_+{}^L = +\mathrm{i}\sqrt{2}\,F^L$ and $\{\bar{F}_K, \bar{F}^{\ddagger J}\}_0 = -\delta_K{}^J$ gives

$$
(s_0\mathcal{O})_{1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon) - s_0\big(\mathcal{O}_{1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon)\big) - \big\{S_{\mathrm{int},1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon),\, \mathcal{O}\big\}_0
  = \operatorname{div}_{\varepsilon\to 0^+}\sum_{\substack{\Gamma,c\\\mathrm{cut\ graphs}}}\mathcal{I}_{\Gamma,c}\big(\check{K}_\varepsilon;\,P(\varepsilon,L)\big). \tag{3.23}
$$

$$
\begin{aligned}
&s_0\Big(\mathcal{O}_{\mathrm{Kon},I,1,\mathrm{div}}^{\mathrm{CT},1,t}{}^J\Big)\Big|_{W\overline{W}} + \Big\{S_{\mathrm{int},1,\mathrm{div}}^{\mathrm{CT}}\Big|_{F\bar{F}},\, -\mathrm{i}\sqrt{2}\,\bar{\phi}_I\bar{F}^{\ddagger J}\Big\}_0\\
&\qquad - \big(s_0\mathcal{O}_{\mathrm{Kon},I}{}^J\big)_{1,\mathrm{div}}^{\mathrm{CT}}\Big|_{W\overline{W}} = 0,
\end{aligned}
$$

Each cut Konishi triangle has a finite limit[6].

> [5] Line reversal reverses both momentum and numerator, fixing the sign of $q_{+\dot{a}}q_-{}^{\dot{a}}$.

> [6] In (3.15), $\mathcal{O}^B_\varepsilon = \mathcal{O} + \mathcal{O}^{\mathrm{CT}}(\varepsilon)$ has weight $\mathrm{e}^{-S/\hbar}$ and vertices $-S_{\mathrm{int}}/\hbar$. Subtracting the $\varepsilon$-singular part of $\mathcal{O}_\varepsilon[L]$ sends $A\log\frac{L}{\varepsilon}$ to $\mathcal{O}^{\mathrm{CT}} = +A\log(\varepsilon\mu^2)$.

> **Lemma 5.1** (Counterterms of the Konishi operator).

In the covariant gauges $Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)$ and in $Q^{\mathrm{GF}}_{\mathrm{split}}$:

(1) At $W = \overline{W} = 0$ the trace obeys $s_0\mathcal{O}_{\mathrm{Kon}} = 0$, so $(s_0\mathcal{O}_{\mathrm{Kon}})_1^{\mathrm{CT}}(\varepsilon) \equiv 0$, and

$$
\begin{gathered}
  \mathcal{O}_{\mathrm{Kon},1,\mathrm{div}}^{\mathrm{CT},\sigma}(\varepsilon)\Big|_{W=\overline{W}=0} = +\textcolor{#a3271f}{(1 - \sigma)}\frac{g^2 C_2(\mathcal{R})}{16\pi^2}\log(\varepsilon\mu^2)\,\mathcal{O}_{\mathrm{Kon}},\\
  \mathcal{O}_{\mathrm{Kon},1,\mathrm{div}}^{\mathrm{CT},\mathrm{std}}\Big|_{W=\overline{W}=0} = \mathcal{O}_{\mathrm{Kon},1,\mathrm{div}}^{\mathrm{CT},\mathrm{split}}\Big|_{W=\overline{W}=0} = 0,
  \end{gathered}
$$

In the $\operatorname{tr}_\mathcal{R}(V_{+\dot{a}}\bar{\lambda}^{\dot{a}})$ channel, (5.4) cancels the $s_0\mathcal{O}_{\mathrm{Kon},I}{}^J$ counterterm (3.23). The cuts are $\sigma$-independent (Proposition 7.2).

$$
\begin{aligned}
\mathcal{O}_{\mathrm{Kon},I,1,\mathrm{div}}^{\mathrm{CT},\sigma,t}{}^J(\varepsilon) &= +\textcolor{#a3271f}{(1 - \sigma)}\frac{g^2\kappa^{AB}(t_A)^N{}_I(t_B)^J{}_L}{16\pi^2}\log(\varepsilon\mu^2)\,\bar{\phi}_N\hat{\psi}_+{}^L\\
&\quad - \frac{\textcolor{#a3271f}{(1 - t)^2}}{16\pi^2}\log(\varepsilon\mu^2)\,W_{ILM}\overline{W}^{JMN}\,\bar{\phi}_N\psi_+{}^L,\\
S_{\mathrm{int},1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon)\Big|_{F\bar{F}} &= -\frac{\textcolor{#a3271f}{(1 - t)^2}}{32\pi^2}\log(\varepsilon\mu^2)\,W_{LMN}\overline{W}^{KMN}\!\int_{\mathbb{R}^4}\mathrm{d}^4x\,F^L\bar{F}_K,\\
\big(s_0\mathcal{O}_{\mathrm{Kon},I}{}^J\big)_{1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon)\Big|_{W\overline{W}} &= -\frac{\mathrm{i}\sqrt{2}\,\textcolor{#a3271f}{(1 - t)^2}}{16\pi^2}\log(\varepsilon\mu^2)\Big(W_{ILM}\overline{W}^{JMN}\,\bar{\phi}_NF^L + \tfrac{1}{2}W_{LMN}\overline{W}^{JMN}\,\bar{\phi}_IF^L\Big).
\end{aligned} \tag{5.4}
$$

$$
(s_0\mathcal{O})_{1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon) - s_0\big(\mathcal{O}_{1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon)\big) - \big\{S_{\mathrm{int},1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon),\, \mathcal{O}\big\}_0
  = \operatorname{div}_{\varepsilon\to 0^+}\sum_{\substack{\Gamma,c\\\mathrm{cut\ graphs}}}\mathcal{I}_{\Gamma,c}\big(\check{K}_\varepsilon;\,P(\varepsilon,L)\big). \tag{3.23}
$$

(2) With $W, \overline{W} \neq 0$ all three terms of (3.23) are nonzero.

For $I = J$ (no sum) the operator counterterm (5.4) produces the bilinears $\bar{\phi}_N\psi_+{}^L$ with the coefficients $W_{ILM}\overline{W}^{IMN}$.

At fixed $I$, the terms diagonal in $(N, L)$ mix $J_I := \bar{\phi}_I\hat{\psi}_+{}^I$ through composite and bulk $\bar{F}F$, $\bar{\psi}\psi$ logarithms. Fix $I$. With $(\overline{W} W)^I{}_J := \overline{W}^{IKL}W_{JKL}$, in units of $\frac{1}{16\pi^2}$,

$$
\begin{gathered}
  \gamma(J_I) = (\overline{W} W)^I{}_I\,J_I + 2\sum_{\substack{K,L\\\mathrm{flavours}}}\overline{W}^{IKL}W_{IKL}\,J_K,\qquad
  \gamma_I := \tfrac{1}{2}(\overline{W} W)^I{}_I,\\
  \gamma\big(\mathcal{O}_{\mathrm{Kon}}\big) = 3\sum_{\substack{I\\\mathrm{flavours}}}(\overline{W} W)^I{}_I\,J_I = 6\sum_{\substack{I\\\mathrm{flavours}}}\gamma_I\,J_I,
  \end{gathered} \tag{5.5}
$$

where $\gamma_I$ is the Yukawa anomalous dimension of chiral field $\phi^I$.

The Yukawa log is constant along $Q^{\mathrm{GF}}_{\mathrm{cov}}(\sigma)$. For one adjoint or $\mathcal{N}=4$ with equal $(\overline{W} W)^I{}_I$ for every $I$, the log of $\mathcal{O}_{\mathrm{Kon}}$ multiplies $\mathcal{O}_{\mathrm{Kon}}$. In $\mathcal{N}=4$ it gives $\gamma_{\mathcal{K}} = \frac{3g^2N}{4\pi^2}$ [24, 19, 20]. The order-$g^2$ gauge log vanishes [23].

> *Proof.*

*(1).*

At $W = \overline{W} = 0$ the colour rotations of $s_0\bar{\phi}_I$ and $s_0\hat{\psi}_+{}^I$ cancel in the trace.

Inserting $P_\sigma(V_\mu, V_\nu) = \kappa^{AB}\delta_{\mu\nu}\mathcal{D}_{\varepsilon,L}$ and averaging by $q_\mu q_\rho\sigma^\rho\bar{\sigma}^\mu \mapsto -q^2$ gives $+g^2\kappa^{AB}(t_A)^N{}_I(t_B)^J{}_L\,q^2\mathcal{D}_{\varepsilon,L}(q)^3$. Mixed exchange $P_\sigma(V_\mu, D) = -\textcolor{#a3271f}{\sigma}\kappa^{AB}q_\mu\mathcal{D}_{\varepsilon,L}$ multiplies it by $-\textcolor{#a3271f}{\sigma}$. The trace log $+\textcolor{#a3271f}{(1-\sigma)}\frac{g^2C_2(\mathcal{R})}{16\pi^2}\log\frac{L}{\varepsilon}$ in (5.3) cancels (5.4).

$$
\begin{gathered}
q_{+\dot{a}}\,q_-{}^{\dot{a}} = +q^2 = -\,q_{-\dot{a}}\,q_+{}^{\dot{a}},\qquad
(\sigma^\mu)_{a\dot{a}}(\sigma_\mu)_{b\dot{b}} = -2\,\varepsilon_{ab}\,\varepsilon_{\dot{a}\dot{b}},\\
\int_{\mathbb{R}^4}\frac{\mathrm{d}^4q}{(2\pi)^4}\,q^2\,\mathcal{D}_{\varepsilon,L}(q)^3 = -\frac{1}{16\pi^2}\log(\varepsilon\mu^2) + \mathcal{O}(1),
\end{gathered} \tag{5.3}
$$

$$
\begin{aligned}
\mathcal{O}_{\mathrm{Kon},I,1,\mathrm{div}}^{\mathrm{CT},\sigma,t}{}^J(\varepsilon) &= +\textcolor{#a3271f}{(1 - \sigma)}\frac{g^2\kappa^{AB}(t_A)^N{}_I(t_B)^J{}_L}{16\pi^2}\log(\varepsilon\mu^2)\,\bar{\phi}_N\hat{\psi}_+{}^L\\
&\quad - \frac{\textcolor{#a3271f}{(1 - t)^2}}{16\pi^2}\log(\varepsilon\mu^2)\,W_{ILM}\overline{W}^{JMN}\,\bar{\phi}_N\psi_+{}^L,\\
S_{\mathrm{int},1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon)\Big|_{F\bar{F}} &= -\frac{\textcolor{#a3271f}{(1 - t)^2}}{32\pi^2}\log(\varepsilon\mu^2)\,W_{LMN}\overline{W}^{KMN}\!\int_{\mathbb{R}^4}\mathrm{d}^4x\,F^L\bar{F}_K,\\
\big(s_0\mathcal{O}_{\mathrm{Kon},I}{}^J\big)_{1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon)\Big|_{W\overline{W}} &= -\frac{\mathrm{i}\sqrt{2}\,\textcolor{#a3271f}{(1 - t)^2}}{16\pi^2}\log(\varepsilon\mu^2)\Big(W_{ILM}\overline{W}^{JMN}\,\bar{\phi}_NF^L + \tfrac{1}{2}W_{LMN}\overline{W}^{JMN}\,\bar{\phi}_IF^L\Big).
\end{aligned} \tag{5.4}
$$

In the channel $\mathcal{O}_{\mathrm{Kon}} \to V_\mu\bar{\lambda}^{\dot{c}}$ the numerators $+2q_\mu(\sigma\cdot q)_{+\dot{c}}$ and $-q^2(\sigma_\mu)_{+\dot{c}} + 2q_\mu(\sigma\cdot q)_{+\dot{c}}$ add to zero under $\langle q_\mu q_\nu\rangle_{S^3} = \frac{1}{4}\delta_{\mu\nu}q^2$.

In $Q^{\mathrm{GF}}_{\mathrm{split}}$, $P^{\mathrm{split}}_{VV} = P^{\mathrm{split}}_{\phi\bar{\phi}} = P^{\mathrm{split}}_{\lambda\bar{\lambda}} = 0$.

*(2).*

The Yukawa output $\bar{\phi}_N\psi_+{}^L$ has tensor $W_{ILM}\overline{W}^{JMN}$. Each chiral field contributes $\gamma_I$ from the bulk counterterm. The factor $2$ comes from $\mu\partial_\mu\log(\varepsilon\mu^2) = 2$.

## 5.2 Selection rules, routing and the diagrams in each gauge

Couple $J\,\mathcal{O}_{\mathrm{Kon},I}{}^J$ to the action (4.1)–(4.4), with $|J| = 1$. Route the matter lines as

$$
\bar{\phi}_I \xrightarrow{\;k_1 = q\;} I_1(p_1) \xrightarrow{\;k_2 = q - p_1\;} I_2(p_2) \xrightarrow{\;k_3 = q - p_1 - p_2\;} \hat{\psi}_+{}^J,\qquad
\partial_{+\dot{a}} \mapsto k_{+\dot{a}} = \mathrm{i}(\sigma^\mu)_{+\dot{a}}k_\mu,
$$

Vertex $I_1$ emits $p_1$, $C$ or $F^L$ and $I_2$ emits $p_2$, $E$ or $\bar{\phi}_N$. For momentum $k$ write $\mathcal{D} := \mathcal{D}_{\varepsilon,L}(k)$.

A single cubic vertex on both legs of $\mathcal{O}_{\mathrm{Kon},I}{}^J$ leaves one output. Its cuts vanish because $s_1$ raises $\mathrm{tdeg} = \mathrm{gh} - R$ by one (Definition 4.1),

$$
\mathrm{tdeg}\big(s_1\mathcal{O}_{\mathrm{Kon},I}{}^J\big) = \mathrm{tdeg}(\bar{\phi}_I) + \mathrm{tdeg}(\hat{\psi}_+{}^J) + 1 = 2,
$$

whereas adjoint fields and antifields have twisted degree at most one for compact reductive $\mathfrak{g}$.

The uncut graph gives the one-letter log $A_1$ (Lemma 3.7(3)). Its bridge to a second vertex is a tree removed by $[\cdots]_{\hbar,\mathrm{irr}}$.

A quartic bubble requires a cut ending on $S^{(4)}$.

A cut pairs conjugate letters. The insertion $S^{(4)}$ contains neither antifields nor $\bar{\phi}^{\ddagger I}, \psi^{\ddagger +}{}_I, \bar{F}_I$.

At open $(I, J)$ and general $(W, \overline{W})$, (4.1)–(4.4) exclude bubbles, internal gluon cuts and quartic scalar cuts. Matter amplitudes stay constant along $t' \in [0,1]$ since $Q^{\mathrm{GF}}_{\mathrm{mid}} = Q^{\mathrm{GF}}_{\mathrm{split}}$.

Subscripts $\mathcal{O}$ and $\mathrm{QME}$ distinguish cuts in $+\{S_{\mathrm{int}}, \mathcal{O}\}_{\check{K}_\varepsilon}$ and $-\frac{1}{2}\{S_{\mathrm{int}}, S_{\mathrm{int}}\}_{\check{K}_\varepsilon}$. The other subscript identifies the cut field.

At $t = t' = 0$ the BRST vertex (4.4) emits a ghost, the Yukawa vertex $\bar{\lambda}$. Cut insertion leg $\bar{\phi}$ or $\psi_+$, or internal $\phi$ or $\bar{\psi}$. Since $Q^{\mathrm{GF}}_{\mathrm{std}}$ annihilates matter antifields (Proposition 4.2), $-\mathrm{i}\sqrt{2}\,\bar{\phi}_I\bar{F}^{\ddagger I}$ couples only through the $\bar{F}^\ddagger\bar{F}$ cut at $\overline{W}$, giving the fifth triangle of order $W\overline{W}$,

$$
\underbrace{\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi}},\;\; \Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+},\;\; \Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}}_{\text{cut from }\{S_{\mathrm{int}},\mathcal{O}\}_{\check{K}_\varepsilon}},
\qquad
\underbrace{\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi},\;\; \Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}}}_{\text{cut from }\{S_{\mathrm{int}},S_{\mathrm{int}}\}_{\check{K}_\varepsilon}}.
$$

At $t = t' = 1$, $P^{\mathrm{split}}_{\phi\bullet} = 0$ excludes Yukawa and $W$ vertices. Two BRST vertices emit ghosts through the Dolbeault lines of Lemma 4.3.

The cuts on both components of $\hat{\psi}_+$ give $\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+}$ and $\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F}^\ddagger}$. The other cuts give $\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}}$ and $\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi}}$.

The common split-gauge bilinear in Figure 5.1 is

$$
\Theta_{\mathrm{split},I}{}^J := -J\,\frac{\mathrm{i}\sqrt{2}\,g^2}{64\pi^2}\,(t_C)^K{}_I(t_E)^J{}_K\,\big(\partial_{+\dot{a}}\mathfrak{c}^C\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big), \tag{5.6}
$$

![**Figure 5.1.** Konishi routing $\bar{\phi}_I \xrightarrow{k_1} I_1(p_1) \xrightarrow{k_2} I_2(p_2) \xrightarrow{k_3} \hat{\psi}_+{}^J$ for $\mathcal{O}_{\mathrm{Kon},I}{}^J = \bar{\phi}_I(\psi_+{}^J - \mathrm{i}\sqrt{2}\,\bar{F}^{\ddagger J})$, with $\mathcal{D} := \mathcal{D}_{\varepsilon,L}(k)$ and external $\xi$. In $Q^{\mathrm{GF}}_{\mathrm{std}}$, outputs $\mathfrak{c}^C\bar{\lambda}^{\dot{a}E}$, $\bar{\lambda}^{\dot{a}C}\mathfrak{c}^E$ carry colour $(t_C)^K{}_I(t_E)^J{}_K$, and $\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}$ emits $W_{ILM}\overline{W}^{JMN}F^L\bar{\phi}_N$, (5.7)–(5.11). Factor $P_t(\phi,\bar{\phi}) = \textcolor{#a3271f}{(1-t)}\mathcal{D}$ removes them at the split endpoint (5.22). Weights in $Q^{\mathrm{GF}}_{\mathrm{split}}$ are $(\frac{1}{9}, \frac{2}{9}, \frac{1}{3}, \frac{1}{3})\Theta_{\mathrm{split},I}{}^J$, (5.13).](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-fig-konishi-combined.png)

## 5.3 The amplitudes in the three gauges

Take $\varepsilon \to 0^+$ at fixed $L$.

In the standard gauge we write $\mathcal{C}_{I,CE}{}^J := +J\,\frac{\mathrm{i}\sqrt{2}\,g^2}{16\pi^2}(t_C)^K{}_I(t_E)^J{}_K$ for the common prefactor.

> **Proposition 5.2** (Colour-open Konishi amplitudes in $Q^{\mathrm{GF}}_{\mathrm{std}}$ and $Q^{\mathrm{GF}}_{\mathrm{split}}$ at general $(\mathfrak{g}, \mathcal{R}, W, \overline{W})$).

Couple $J\,\mathcal{O}_{\mathrm{Kon},I}{}^J$ to the action of Definition 4.1 at general $(\mathfrak{g}, \mathcal{R}, W, \overline{W})$ and fix any finite $L > 0$.

As $\varepsilon \to 0^+$, Figure 5.1 has finite triangle amplitudes independent of $L$ and the renormalization scale.

(1) *Standard gauge and the exactness of the open-index logarithms.*

The amplitudes $\mathcal{A}(\Gamma) := \lim_{\varepsilon\to 0^+}\mathcal{I}_\varepsilon(\Gamma; L)$ of Figure 5.1(a) are

$$
\begin{align}
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi}}) &= +\mathcal{C}_{I,CE}{}^J\Big[\tfrac{1}{6}(\partial_{+\dot{a}}\mathfrak{c}^C)\bar{\lambda}^{\dot{a}E} + \big(\tfrac{1}{12} - \tfrac{1}{2}\log\tfrac{3}{2}\big)\mathfrak{c}^C(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}E})\Big], \tag{5.7} \\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi}) &= +\mathcal{C}_{I,CE}{}^J\Big[\big(\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\mathfrak{c}^C)\bar{\lambda}^{\dot{a}E} + \big(\!-\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)\mathfrak{c}^C(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}E})\Big], \tag{5.8} \\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}}) &= +\mathcal{C}_{I,CE}{}^J\Big[\big(\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}C})\mathfrak{c}^E + \big(\!-\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)\bar{\lambda}^{\dot{a}C}(\partial_{+\dot{a}}\mathfrak{c}^E)\Big], \tag{5.9} \\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+}) &= -\mathcal{C}_{I,CE}{}^J\Big[\big(\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}C})\mathfrak{c}^E + \tfrac{1}{6}\bar{\lambda}^{\dot{a}C}(\partial_{+\dot{a}}\mathfrak{c}^E)\Big], \tag{5.10} \\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}) &= -J\,\frac{\mathrm{i}\sqrt{2}}{16\pi^2}\big(\!\log\tfrac{3}{2}\big)\,W_{ILM}\overline{W}^{JMN}\,F^L\bar{\phi}_N, \tag{5.11}
\end{align}
$$

and their sum is the raw standard-gauge bilinear

$$
\Theta_{\mathrm{std},I}{}^J = \mathcal{C}_{I,CE}{}^J\Big[\big(\tfrac{1}{4} + \tfrac{1}{2}\log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\mathfrak{c}^C)\bar{\lambda}^{\dot{a}E} - \big(\tfrac{1}{4} - \tfrac{1}{2}\log\tfrac{3}{2}\big)\bar{\lambda}^{\dot{a}C}(\partial_{+\dot{a}}\mathfrak{c}^E)\Big] - J\,\frac{\mathrm{i}\sqrt{2}}{16\pi^2}\big(\!\log\tfrac{3}{2}\big)W_{ILM}\overline{W}^{JMN}F^L\bar{\phi}_N .
$$

The logarithm $\log\frac{3}{2}$ multiplies $[t_E, t_C]^J{}_I$ and $W_{ILM}\overline{W}^{JMN}$. Its local primitive $\mathcal{H}_{\mathrm{Kon},I}{}^J(t) := J\,h_I{}^J(t)$ is

$$
\begin{aligned}
  h_I{}^J(t) &= -\frac{\mathrm{i}\sqrt{2}\,g^2}{64\pi^2}\,\textcolor{#a3271f}{(1 - t)}\,(t_C)^K{}_I(t_E)^J{}_K\Big[\big(\tfrac{1}{2} + \log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\mathfrak{c}^C)V_+{}^{\dot{a}E} - \big(\tfrac{1}{2} - \log\tfrac{3}{2}\big)V_{+\dot{a}}{}^C(\partial_+{}^{\dot{a}}\mathfrak{c}^E)\Big]\\
  &\quad + \frac{\mathrm{i}\sqrt{2}}{16\pi^2}\,\textcolor{#a3271f}{(1 - t)^2}\big(\!\log\tfrac{3}{2}\big)\,W_{ILM}\overline{W}^{JMN}\,P_{\mathrm{ac},0}(F^L)\,\bar{\phi}_N,
  \end{aligned} \tag{5.12}
$$

Thus $\Theta_{\mathrm{std},I}{}^J = \Theta_{\mathrm{split},I}{}^J + (Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})\mathcal{H}_{\mathrm{Kon},I}{}^J(0)$. Extracting the odd source gives $s_1^{\mathrm{std}}(\bar{\phi}_I\hat{\psi}_+{}^J) - s_1^{\mathrm{split}}(\bar{\phi}_I\hat{\psi}_+{}^J) = (Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})\,h_I{}^J(0)$[7].

The projection $\pi$ of Section 4.3 gives $\pi(\Theta_{\mathrm{std},I}{}^J) = \Theta_{\mathrm{split},I}{}^J$, and on the trace at $W = \overline{W} = 0$ the logarithms cancel, $\Theta_{\mathrm{std},I}{}^I = +J\,\frac{\mathrm{i}\sqrt{2}\,g^2}{32\pi^2}\operatorname{tr}_\mathcal{R}\big((\partial_{+\dot{a}}\mathfrak{c})\bar{\lambda}^{\dot{a}}\big)$.

[7] Odd source parity $|J| = 1$ gives $(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})(J\,h) = -J\,(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})h$. With $\Theta = -J\,s_1$ this fixes the sign of $h_I{}^J$.

(2) *Split gauge.*

At the split endpoint $P^{\mathrm{split}}_{\phi\bar{\phi}} = 0$ removes all standard triangles, including $\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}$. The survivors give

$$
\begin{aligned}
  \mathcal{A}(\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+}) &= \tfrac{1}{9}\,\Theta_{\mathrm{split},I}{}^J,&\qquad
  \mathcal{A}(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F}^\ddagger}) &= \tfrac{2}{9}\,\Theta_{\mathrm{split},I}{}^J,\\
  \mathcal{A}(\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}}) &= \tfrac{1}{3}\,\Theta_{\mathrm{split},I}{}^J,&\qquad
  \mathcal{A}(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi}}) &= \tfrac{1}{3}\,\Theta_{\mathrm{split},I}{}^J,
  \end{aligned} \tag{5.13}
$$

whose sum is $\Theta_{\mathrm{split},I}{}^J = -J\,s_1^{\mathrm{split}}(\mathcal{O}_{\mathrm{Kon},I}{}^J)$, that is $s_1^{\mathrm{split}}(\bar{\phi}_I\hat{\psi}_+{}^J) = +\frac{\mathrm{i}\sqrt{2}\,g^2}{64\pi^2}(t_C)^K{}_I(t_E)^J{}_K(\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E)$.

Along the whole path the total amplitude is

$$
\begin{gathered}
  \Theta_{t,I}{}^J = \Theta_{\mathrm{split},I}{}^J + (Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})\,\mathcal{H}_{\mathrm{Kon},I}{}^J(t),\\
  s_1^{t}(\bar{\phi}_I\hat{\psi}_+{}^J) - s_1^{\mathrm{split}}(\bar{\phi}_I\hat{\psi}_+{}^J) = (Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})\,h_I{}^J(t)\qquad(t \in [0,1]),
  \end{gathered} \tag{5.14}
$$

constant in $t' \in [0,1]$.

(3) *Physical supercharge.*

By (4.8),

$$
(s_{\mathrm{BRST}} + Q_-)V_{+\dot{a}}{}^A = -(\nabla_{+\dot{a}}\mathfrak{c})^A - 2\,\bar{\lambda}_{\dot{a}}{}^A,\qquad
Q_- V_{-\dot{a}}{}^A = 0, \tag{4.8}
$$

$$
-\frac{\mathrm{i}\sqrt{2}\,g^2}{32\pi^2}\operatorname{tr}_\mathcal{R}\big((\partial_{+\dot{a}}\mathfrak{c})\bar{\lambda}^{\dot{a}}\big) - \frac{\mathrm{i}\sqrt{2}\,g^2}{16\pi^2}\operatorname{tr}_\mathcal{R}\big(\bar{\lambda}_{\dot{a}}\bar{\lambda}^{\dot{a}}\big) = (Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})\Big(\frac{\mathrm{i}\sqrt{2}\,g^2}{32\pi^2}\operatorname{tr}_\mathcal{R}\big(V_{+\dot{a}}\bar{\lambda}^{\dot{a}}\big)\Big), \tag{5.15}
$$

In (5.2), the finite shift $\delta\mathcal{O}_1 = -\frac{\mathrm{i}\sqrt{2}\,g^2}{32\pi^2}\operatorname{tr}_\mathcal{R}(V_{+\dot{a}}\bar{\lambda}^{\dot{a}})$ cancels the ghost-number-one term and removes $F^L\bar{\phi}_N = (Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})(P_{\mathrm{ac},0}(F^L)\bar{\phi}_N)$ at order $W\overline{W}$. Along the gauge path, modulo field equations on two outputs,

$$
\widetilde{s}_1\mathcal{O} := s_1\mathcal{O} + s_0\,\delta\mathcal{O}_1,
\qquad
Q_1\mathcal{O} = \widetilde{s}_1\mathcal{O}\big|_{\mathfrak{c} = \varphi^\ddagger = 0}\quad\text{modulo equations of motion}, \tag{5.2}
$$

$$
(Q_0 + \hbar Q_1)\big(\bar{\phi}_I\psi_+{}^I\big) = -\mathrm{i}\sqrt{2}\,\bar{\phi}_I\partial^I\overline{W}(\bar{\phi}) + \hbar\,\frac{\mathrm{i}\sqrt{2}\,g^2}{16\pi^2}\,\operatorname{tr}_\mathcal{R}\big(\bar{\lambda}_{\dot{a}}\bar{\lambda}^{\dot{a}}\big).
$$

> *Proof.*

*Proper times and momentum shift.*

A triangle with the cut on line $m$ and propagators on lines $a, b$ carries $\check{K}_\varepsilon(k_m)\,\mathcal{D}_{\varepsilon,L}(k_a)\,\mathcal{D}_{\varepsilon,L}(k_b)$.

Substituting $\mathcal{D}_{\varepsilon,L}(k_a) = \int_\varepsilon^L\mathrm{e}^{-\tau_ak_a^2}\mathrm{d}\tau_a$ and $\check{K}_\varepsilon(k_m) = \big[\mathrm{e}^{-\tau_mk_m^2}\big]_{\tau_m=0}^{\tau_m=\varepsilon}$ on $(\tau_a, \tau_b) \in [\varepsilon, L]^2$ gives the value at $\tau_m = \varepsilon$ minus the value at $\tau_m = 0$.

Put $\tau_{\mathrm{tot}} := \tau_1 + \tau_2 + \tau_3$.

Completing the square gives

$$
\tau_1q^2 + \tau_2(q-p_1)^2 + \tau_3(q-p_1-p_2)^2 = \tau_{\mathrm{tot}}(q')^2 + \Delta_\tau,\qquad
q = q' + \frac{(\tau_2+\tau_3)p_1 + \tau_3p_2}{\tau_{\mathrm{tot}}},
$$

with $\Delta_\tau := \frac{1}{\tau_{\mathrm{tot}}}\big(\tau_1\tau_2p_1^2 + \tau_2\tau_3p_2^2 + \tau_1\tau_3(p_1+p_2)^2\big)$, so that $k_i = q' + k_i^*$ with

$$
k_1^* = \frac{(\tau_2+\tau_3)p_1 + \tau_3p_2}{\tau_{\mathrm{tot}}},\qquad
k_2^* = \frac{-\tau_1p_1 + \tau_3p_2}{\tau_{\mathrm{tot}}},\qquad
k_3^* = \frac{-\tau_1p_1 - (\tau_1+\tau_2)p_2}{\tau_{\mathrm{tot}}}. \tag{5.16}
$$

Gaussian averages $\int\frac{\mathrm{d}^4q'}{(2\pi)^4}\mathrm{e}^{-\tau_{\mathrm{tot}}(q')^2} = \frac{1}{16\pi^2\tau_{\mathrm{tot}}^2}$ and $\int\frac{\mathrm{d}^4q'}{(2\pi)^4}q'_{+\dot{a}}\mathrm{e}^{-\tau_{\mathrm{tot}}(q')^2} = 0$ evaluate linear numerators in $k_i$ at $k_i^*$, with factor $\frac{\mathrm{e}^{-\Delta_\tau}}{16\pi^2\tau_{\mathrm{tot}}^2}$.

*Standard-gauge line factors.*

On $Q^{\mathrm{GF}}_{t,0}$ the scalar line is $P_t(\phi^M, \bar{\phi}_N)(k) = \textcolor{#a3271f}{(1 - t)}\delta^M{}_N\mathcal{D}_{\varepsilon,L}(k)$. The completed line with momentum $k$ from $\bar{\psi}_{\dot{a}}$ to $\hat{\psi}_+$,

$$
P_t(\hat{\psi}_+{}^J, \bar{\psi}_{\dot{a}M})(k) = \Big[-\mathrm{i}\big(1 - \tfrac{2}{3}\textcolor{#a3271f}{t}\big) - \mathrm{i}\sqrt{2}\cdot\tfrac{\sqrt{2}}{3}\textcolor{#a3271f}{t}\Big]\delta^J{}_Mk_{+\dot{a}}\mathcal{D}_{\varepsilon,L}(k) = -\mathrm{i}\,\delta^J{}_Mk_{+\dot{a}}\mathcal{D}_{\varepsilon,L}(k),
$$

is independent of $t$.

The signed cubic vertices come from $-S_{\rm int}$ in (4.1)–(4.4). At $0

With $\widehat{\mathcal{C}}_{I,CE}{}^J := +J\,\mathrm{i}\sqrt{2}\,g^2(t_C)^K{}_I(t_E)^J{}_K$ and the Grassmann letters ordered as written, they give at finite $(\varepsilon, L)$

$$
\begin{aligned}
\mathcal{I}_{\varepsilon,t}(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi}}; L) &= -\textcolor{#a3271f}{(1-t)}\,\widehat{\mathcal{C}}_{I,CE}{}^J\,\mathfrak{c}^C(p_1)\bar{\lambda}^{\dot{a}E}(p_2)\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,(k_3)_{+\dot{a}}\,\check{K}_\varepsilon(k_1)\mathcal{D}_{\varepsilon,L}(k_2)\mathcal{D}_{\varepsilon,L}(k_3),\\
\mathcal{I}_{\varepsilon,t}(\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi}; L) &= +\textcolor{#a3271f}{(1-t)}\,\widehat{\mathcal{C}}_{I,CE}{}^J\,\mathfrak{c}^C(p_1)\bar{\lambda}^{\dot{a}E}(p_2)\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,(k_3)_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k_1)\check{K}_\varepsilon(k_2)\mathcal{D}_{\varepsilon,L}(k_3),\\
\mathcal{I}_{\varepsilon,t}(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}}; L) &= +\textcolor{#a3271f}{(1-t)}\,\widehat{\mathcal{C}}_{I,CE}{}^J\,\bar{\lambda}^{\dot{a}C}(p_1)\mathfrak{c}^E(p_2)\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,(k_3)_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k_1)\check{K}_\varepsilon(k_2)\mathcal{D}_{\varepsilon,L}(k_3),\\
\mathcal{I}_{\varepsilon,t}(\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+}; L) &= -\textcolor{#a3271f}{(1-t)}\,\widehat{\mathcal{C}}_{I,CE}{}^J\,\bar{\lambda}^{\dot{a}C}(p_1)\mathfrak{c}^E(p_2)\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,(k_2)_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k_1)\mathcal{D}_{\varepsilon,L}(k_2)\check{K}_\varepsilon(k_3),\\
\mathcal{I}_{\varepsilon,t}(\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}; L) &= +\textcolor{#a3271f}{(1-t)^2}J\,\mathrm{i}\sqrt{2}\,W_{ILM}\overline{W}^{JMN}F^L(p_1)\bar{\phi}_N(p_2)\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,\mathcal{D}_{\varepsilon,L}(k_1)\mathcal{D}_{\varepsilon,L}(k_2)\check{K}_\varepsilon(k_3).
\end{aligned} \tag{5.17}
$$

Scalar propagators give $\textcolor{#a3271f}{(1-t)}$ per Yukawa–BRST triangle and $\textcolor{#a3271f}{(1-t)^2}$ for the two-scalar $W\overline{W}$ triangle.

*Subtracted cutoff limit.*

Since $|\check{K}_\varepsilon(k)| \le \min(1, \varepsilon k^2)$, the surviving contribution comes from loop $k^2$ of order $\varepsilon^{-1}$.

For the scalar triangle at zero external momentum, with $(\tau_a, \tau_b) = (\varepsilon u, \varepsilon v)$,

$$
\begin{gathered}\text{bridge:}\ \ \check{K}_\varepsilon(p) = -\varepsilon p^2 + \mathcal{O}(\varepsilon^2p^4) \to 0,\\
\text{loop:}\ \ \int\!\frac{\mathrm{d}^4k}{(2\pi)^4}\,\check{K}_\varepsilon(k)\,\mathcal{D}_{\varepsilon,L}(k)^2
= \frac{1}{16\pi^2}\int_{[1,L/\varepsilon]^2}\Big[\frac{1}{(1+u+v)^2} - \frac{1}{(u+v)^2}\Big]\mathrm{d} u\,\mathrm{d} v :\end{gathered} \tag{5.18}
$$

Each term grows as $\frac{1}{16\pi^2}\log\frac{L}{\varepsilon}$. Their absolutely integrable difference localizes at proper times of order $\varepsilon$.

For $n_i \in \{1, u, v, 1+u, 1+v\}$, the weights $\frac{n_i}{(1+u+v)^3}$ at $\tau_m = \varepsilon$ and $\frac{n_i}{(u+v)^3}$ at $\tau_m = 0$ differ by $\mathcal{O}((u+v)^{-3})$. Dominated convergence applies to the exponentials. The remainder is $\mathcal{O}(\varepsilon\log\frac{L}{\varepsilon})$.

The domain $[1, L/\varepsilon]^2$ tends to $[1,\infty)^2$, independently of $L$.

*Three proper-time integrals.*

Integrating first over $v$ and then over $u$,

$$
\begin{aligned}
\int_1^\infty\!\mathrm{d} u\int_1^\infty\!\frac{\mathrm{d} v}{(1+u+v)^3} &= \int_1^\infty\frac{\mathrm{d} u}{2(2+u)^2} = \frac{1}{6},\\
\int_1^\infty\!\mathrm{d} u\int_1^\infty\!\Big[\frac{1}{(1+u+v)^2} - \frac{1}{(u+v)^2}\Big]\mathrm{d} v &= \int_1^\infty\Big[\frac{1}{2+u} - \frac{1}{1+u}\Big]\mathrm{d} u = -\log\frac{3}{2},\\
\int_1^\infty\!\mathrm{d} u\int_1^\infty\!\Big[\frac{v}{(1+u+v)^3} - \frac{v}{(u+v)^3}\Big]\mathrm{d} v &= \int_1^\infty\Big[\frac{3+u}{2(2+u)^2} - \frac{2+u}{2(1+u)^2}\Big]\mathrm{d} u = -\frac{1}{2}\log\frac{3}{2} - \frac{1}{12}.
\end{aligned} \tag{5.19}
$$

For the third line use $\int_1^\infty\frac{v\,\mathrm{d} v}{(c+v)^3} = \frac{1}{c+1} - \frac{c}{2(c+1)^2} = \frac{c+2}{2(c+1)^2}$ with $c = 1+u$ and $c = u$. The $u$-integrand $\frac{1}{2}\big[\frac{1}{2+u} - \frac{1}{1+u} + \frac{1}{(2+u)^2} - \frac{1}{(1+u)^2}\big]$ integrates to $\frac{1}{2}(-\log\frac{3}{2} + \frac{1}{3} - \frac{1}{2})$.

The symmetry $u \leftrightarrow v$ gives the same integral $\frac{1}{6} - \frac{1}{2}\log\frac{3}{2} - \frac{1}{12} = \frac{1}{12} - \frac{1}{2}\log\frac{3}{2}$ for $1+u$ and $1+v$.

*Standard-gauge amplitudes.*

At $I_1$ and $I_2$ the momenta act by $(p_1)_{+\dot{a}}X(p_1) \mapsto \partial_{+\dot{a}}X$ and $(p_2)_{+\dot{a}}Y(p_2) \mapsto \partial_{+\dot{a}}Y$, respectively. The common normalization is $\widehat{\mathcal{C}}_{I,CE}{}^J/(16\pi^2) = \mathcal{C}_{I,CE}{}^J$.

Substituting (5.16) into (5.17), the integrals (5.19) weight $\frac{1}{16\pi^2}p_{1,+\dot{a}}$ and $\frac{1}{16\pi^2}p_{2,+\dot{a}}$.

$$
k_1^* = \frac{(\tau_2+\tau_3)p_1 + \tau_3p_2}{\tau_{\mathrm{tot}}},\qquad
k_2^* = \frac{-\tau_1p_1 + \tau_3p_2}{\tau_{\mathrm{tot}}},\qquad
k_3^* = \frac{-\tau_1p_1 - (\tau_1+\tau_2)p_2}{\tau_{\mathrm{tot}}}. \tag{5.16}
$$

$$
\begin{aligned}
\mathcal{I}_{\varepsilon,t}(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi}}; L) &= -\textcolor{#a3271f}{(1-t)}\,\widehat{\mathcal{C}}_{I,CE}{}^J\,\mathfrak{c}^C(p_1)\bar{\lambda}^{\dot{a}E}(p_2)\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,(k_3)_{+\dot{a}}\,\check{K}_\varepsilon(k_1)\mathcal{D}_{\varepsilon,L}(k_2)\mathcal{D}_{\varepsilon,L}(k_3),\\
\mathcal{I}_{\varepsilon,t}(\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi}; L) &= +\textcolor{#a3271f}{(1-t)}\,\widehat{\mathcal{C}}_{I,CE}{}^J\,\mathfrak{c}^C(p_1)\bar{\lambda}^{\dot{a}E}(p_2)\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,(k_3)_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k_1)\check{K}_\varepsilon(k_2)\mathcal{D}_{\varepsilon,L}(k_3),\\
\mathcal{I}_{\varepsilon,t}(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}}; L) &= +\textcolor{#a3271f}{(1-t)}\,\widehat{\mathcal{C}}_{I,CE}{}^J\,\bar{\lambda}^{\dot{a}C}(p_1)\mathfrak{c}^E(p_2)\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,(k_3)_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k_1)\check{K}_\varepsilon(k_2)\mathcal{D}_{\varepsilon,L}(k_3),\\
\mathcal{I}_{\varepsilon,t}(\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+}; L) &= -\textcolor{#a3271f}{(1-t)}\,\widehat{\mathcal{C}}_{I,CE}{}^J\,\bar{\lambda}^{\dot{a}C}(p_1)\mathfrak{c}^E(p_2)\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,(k_2)_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k_1)\mathcal{D}_{\varepsilon,L}(k_2)\check{K}_\varepsilon(k_3),\\
\mathcal{I}_{\varepsilon,t}(\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}; L) &= +\textcolor{#a3271f}{(1-t)^2}J\,\mathrm{i}\sqrt{2}\,W_{ILM}\overline{W}^{JMN}F^L(p_1)\bar{\phi}_N(p_2)\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,\mathcal{D}_{\varepsilon,L}(k_1)\mathcal{D}_{\varepsilon,L}(k_2)\check{K}_\varepsilon(k_3).
\end{aligned} \tag{5.17}
$$

$$
\begin{aligned}
\int_1^\infty\!\mathrm{d} u\int_1^\infty\!\frac{\mathrm{d} v}{(1+u+v)^3} &= \int_1^\infty\frac{\mathrm{d} u}{2(2+u)^2} = \frac{1}{6},\\
\int_1^\infty\!\mathrm{d} u\int_1^\infty\!\Big[\frac{1}{(1+u+v)^2} - \frac{1}{(u+v)^2}\Big]\mathrm{d} v &= \int_1^\infty\Big[\frac{1}{2+u} - \frac{1}{1+u}\Big]\mathrm{d} u = -\log\frac{3}{2},\\
\int_1^\infty\!\mathrm{d} u\int_1^\infty\!\Big[\frac{v}{(1+u+v)^3} - \frac{v}{(u+v)^3}\Big]\mathrm{d} v &= \int_1^\infty\Big[\frac{3+u}{2(2+u)^2} - \frac{2+u}{2(1+u)^2}\Big]\mathrm{d} u = -\frac{1}{2}\log\frac{3}{2} - \frac{1}{12}.
\end{aligned} \tag{5.19}
$$

The two columns give the derivative weights on the first and second output.

$$
\def\arraystretch{1.3}
\begin{array}{lcc}
\text{graph (cut line, numerator)} & p_1\text{ weight} & p_2\text{ weight}\\
\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi}}\ (1,\ k_3^*) & -\frac{1}{6} & \frac{1}{2}\log\tfrac{3}{2} - \frac{1}{12}\\
\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi},\ \Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}}\ (2,\ k_3^*) & \frac{1}{2}\log\tfrac{3}{2} + \frac{1}{12} & \frac{1}{2}\log\tfrac{3}{2} - \frac{1}{12}\\
\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+}\ (3,\ k_2^*) & \frac{1}{2}\log\tfrac{3}{2} + \frac{1}{12} & \frac{1}{6}
\end{array}
$$

> **Standard gauge.** Cut on $k_1$.

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi}}$ in the standard gauge.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-g0-01.png)

$$
\begin{aligned}
I_1&=-\mathrm i g\,\mathfrak c^{C}\bar\phi_{K}(t_C)^{K}{}_{I}\bar\phi^{\ddagger I},\\
I_2&=+\mathrm i\sqrt2\,g\,\bar\psi_{\dot aJ}(t_E)^{J}{}_{K}\bar\lambda^{\dot aE}\phi^{K}.
\end{aligned}
$$

The scalar $k_2$ carries $\mathcal D_{\varepsilon,L}(k_2)$ and the fermion $k_3$ carries $-\mathrm i(k_3)_{+\dot a}\mathcal D_{\varepsilon,L}(k_3)$.

$$
(-\mathrm i g)(+\mathrm i\sqrt2 g)(-\mathrm i)=-\mathrm i\sqrt2 g^2.
$$

$$
\begin{aligned}\mathcal{I}_{\varepsilon,0}(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi}}; L) &= -\,J\,\mathrm i\sqrt2\,g^2(t_E)^J{}_K(t_C)^K{}_I\,\mathfrak{c}^C(p_1)\bar{\lambda}^{\dot{a}E}(p_2)\\[-2pt]&\quad{}\times\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,(k_3)_{+\dot{a}}\,\check{K}_\varepsilon(k_1)\mathcal{D}_{\varepsilon,L}(k_2)\mathcal{D}_{\varepsilon,L}(k_3)\\
(p_1,p_2)\text{ coefficients after the vertex sign}&= (-1)\left(-\frac16,\frac12\log\frac32-\frac1{12}\right)\\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi}}) &= +J\,\frac{\mathrm i\sqrt2\,g^2}{16\pi^2}(t_E)^J{}_K(t_C)^K{}_I\Big[\tfrac{1}{6}(\partial_{+\dot{a}}\mathfrak{c}^C)\bar{\lambda}^{\dot{a}E} + \big(\tfrac{1}{12} - \tfrac{1}{2}\log\tfrac{3}{2}\big)\mathfrak{c}^C(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}E})\Big]\end{aligned}
$$

> **Standard gauge.** Cut on $k_2$.

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi}$ in the standard gauge.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-g0-02.png)

$$
\begin{aligned}
I_1&=+\mathrm i g\,\mathfrak c^{C}(t_C)^{K}{}_{I}\phi^{I}\phi^\ddagger_{K},\\
I_2&=+\mathrm i\sqrt2\,g\,\bar\psi_{\dot aJ}(t_E)^{J}{}_{K}\bar\lambda^{\dot aE}\phi^{K}.
\end{aligned}
$$

The scalar $k_1$ carries $\mathcal D_{\varepsilon,L}(k_1)$ and the fermion $k_3$ carries $-\mathrm i(k_3)_{+\dot a}\mathcal D_{\varepsilon,L}(k_3)$.

$$
(+\mathrm i g)(+\mathrm i\sqrt2 g)(-\mathrm i)=+\mathrm i\sqrt2 g^2.
$$

$$
\begin{aligned}\mathcal{I}_{\varepsilon,0}(\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi}; L) &= +\,J\,\mathrm i\sqrt2\,g^2(t_E)^J{}_K(t_C)^K{}_I\,\mathfrak{c}^C(p_1)\bar{\lambda}^{\dot{a}E}(p_2)\\[-2pt]&\quad{}\times\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,(k_3)_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k_1)\check{K}_\varepsilon(k_2)\mathcal{D}_{\varepsilon,L}(k_3)\\
(p_1,p_2)\text{ coefficients after the vertex sign}&= (+1)\left(\frac1{12}+\frac12\log\frac32,-\frac1{12}+\frac12\log\frac32\right)\\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi}) &= +J\,\frac{\mathrm i\sqrt2\,g^2}{16\pi^2}(t_E)^J{}_K(t_C)^K{}_I\Big[\big(\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\mathfrak{c}^C)\bar{\lambda}^{\dot{a}E} + \big(\!-\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)\mathfrak{c}^C(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}E})\Big]\end{aligned}
$$

> **Standard gauge.** Cut on $k_2$.

![$\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}}$ in the standard gauge.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-g0-03.png)

$$
\begin{aligned}
I_1&=+\mathrm i\sqrt2\,g\,\bar\psi_{\dot aK}(t_C)^{K}{}_{I}\bar\lambda^{\dot aC}\phi^{I},\\
I_2&=-\mathrm i g\,\mathfrak c^{E}\bar\psi_{\dot b\,J}(t_E)^{J}{}_{K}\bar\psi^{\ddagger\dot b\,K}.
\end{aligned}
$$

The scalar $k_1$ carries $\mathcal D_{\varepsilon,L}(k_1)$ and the fermion $k_3$ carries $-\mathrm i(k_3)_{+\dot a}\mathcal D_{\varepsilon,L}(k_3)$.

$$
(-1)(+\mathrm i\sqrt2 g)(-\mathrm i g)(-\mathrm i)=+\mathrm i\sqrt2 g^2.
$$

$$
\begin{aligned}\mathcal{I}_{\varepsilon,0}(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}}; L) &= +\,J\,\mathrm i\sqrt2\,g^2(t_E)^J{}_K(t_C)^K{}_I\,\bar{\lambda}^{\dot{a}C}(p_1)\mathfrak{c}^E(p_2)\\[-2pt]&\quad{}\times\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,(k_3)_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k_1)\check{K}_\varepsilon(k_2)\mathcal{D}_{\varepsilon,L}(k_3)\\
(p_1,p_2)\text{ coefficients after the vertex sign}&= (+1)\left(\frac1{12}+\frac12\log\frac32,-\frac1{12}+\frac12\log\frac32\right)\\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}}) &= +J\,\frac{\mathrm i\sqrt2\,g^2}{16\pi^2}(t_E)^J{}_K(t_C)^K{}_I\Big[\big(\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}C})\mathfrak{c}^E + \big(\!-\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)\bar{\lambda}^{\dot{a}C}(\partial_{+\dot{a}}\mathfrak{c}^E)\Big]\end{aligned}
$$

> **Standard gauge.** Cut on $k_3$.

![$\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+}$ in the standard gauge.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-g0-05.png)

$$
\begin{aligned}
I_1&=+\mathrm i\sqrt2\,g\,\bar\psi_{\dot aK}(t_C)^{K}{}_{I}\bar\lambda^{\dot aC}\phi^{I},\\
I_2&=+\mathrm i g\,\mathfrak c^{E}(t_E)^{J}{}_{K}\psi_+^{K}\psi^{\ddagger+}_{J}.
\end{aligned}
$$

The scalar $k_1$ carries $\mathcal D_{\varepsilon,L}(k_1)$ and the fermion $k_2$ carries $-\mathrm i(k_2)_{+\dot a}\mathcal D_{\varepsilon,L}(k_2)$.

$$
(-1)(+\mathrm i\sqrt2 g)(+\mathrm i g)(-\mathrm i)=-\mathrm i\sqrt2 g^2.
$$

$$
\begin{aligned}\mathcal{I}_{\varepsilon,0}(\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+}; L) &= -\,J\,\mathrm i\sqrt2\,g^2(t_E)^J{}_K(t_C)^K{}_I\,\bar{\lambda}^{\dot{a}C}(p_1)\mathfrak{c}^E(p_2)\\[-2pt]&\quad{}\times\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,(k_2)_{+\dot{a}}\,\mathcal{D}_{\varepsilon,L}(k_1)\mathcal{D}_{\varepsilon,L}(k_2)\check{K}_\varepsilon(k_3)\\
(p_1,p_2)\text{ coefficients after the vertex sign}&= (-1)\left(\frac1{12}+\frac12\log\frac32,\frac16\right)\\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+}) &= -J\,\frac{\mathrm i\sqrt2\,g^2}{16\pi^2}(t_E)^J{}_K(t_C)^K{}_I\Big[\big(\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}C})\mathfrak{c}^E + \tfrac{1}{6}\bar{\lambda}^{\dot{a}C}(\partial_{+\dot{a}}\mathfrak{c}^E)\Big]\end{aligned}
$$

> **Standard gauge.** Cut on $k_3$.

![$\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}$ in the standard gauge.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-g0-04.png)

$$
\begin{aligned}
I_1&=+\tfrac12 W_{ILM}F^L\phi^I\phi^M,\\
I_2&=+\tfrac12\overline W^{JMN}\bar F_J\bar\phi_M\bar\phi_N.
\end{aligned}
$$

Two scalar contractions cancel each $1/2$. The insertion contributes $-\mathrm i\sqrt2\,\bar F^{\ddagger J}$. The $\bar F_K$–$\bar F^{\ddagger J}$ cut has sign $-1$.

$$
(-\mathrm i\sqrt2)(-1)\big(2\cdot\tfrac12\big)^2=+\mathrm i\sqrt2.
$$

$$
\begin{aligned}\mathcal{I}_{\varepsilon,0}(\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}; L) &= +J\,\mathrm{i}\sqrt{2}\,W_{ILM}\overline{W}^{JMN}F^L(p_1)\bar{\phi}_N(p_2)\\[-2pt]&\quad{}\times\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,\mathcal{D}_{\varepsilon,L}(k_1)\mathcal{D}_{\varepsilon,L}(k_2)\check{K}_\varepsilon(k_3)\\
\int_1^\infty\!\left(\frac1{u+2}-\frac1{u+1}\right)\mathrm du&=-\log\frac32\\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}) &= -J\,\frac{\mathrm{i}\sqrt{2}}{16\pi^2}\big(\!\log\tfrac{3}{2}\big)\,W_{ILM}\overline{W}^{JMN}\,F^L\bar{\phi}_N\end{aligned}
$$

> Proof (continued).

In the sum, $(\partial_{+\dot{a}}\mathfrak{c}^C)\bar{\lambda}^{\dot{a}E}$ carries $\frac{1}{6} + \frac{1}{12} + \frac{1}{2}\log\frac{3}{2}$ and $\bar{\lambda}^{\dot{a}C}(\partial_{+\dot{a}}\mathfrak{c}^E)$ carries $-\frac{1}{12} + \frac{1}{2}\log\frac{3}{2} - \frac{1}{6}$. Both $\mathfrak{c}^C(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}E})$ and $(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}C})\mathfrak{c}^E$ cancel, giving $\Theta_{\mathrm{std},I}{}^J$.

On the trace, $\operatorname{tr}_\mathcal{R}(t_Ct_E)$ is symmetric and $\bar{\lambda}^{\dot{a}C}(\partial_{+\dot{a}}\mathfrak{c}^E) = -(\partial_{+\dot{a}}\mathfrak{c}^E)\bar{\lambda}^{\dot{a}C}$. The logs cancel, leaving $\frac{1}{2}\mathcal{C}_{I,CE}{}^I(\partial_{+\dot{a}}\mathfrak{c}^C)\bar{\lambda}^{\dot{a}E}$.

*Primitive of the gauge difference.*

The free differential acts by $(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})V_{+\dot{a}}{}^A = -\partial_{+\dot{a}}\mathfrak{c}^A - 2\bar{\lambda}_{\dot{a}}{}^A$ and $(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})\mathfrak{c}^A = 0$; with $|\partial_+\mathfrak{c}| = 1$, $|V_+| = 0$ and $w_{\dot{a}}z^{\dot{a}} = -w^{\dot{a}}z_{\dot{a}}$,

$$
\begin{aligned}
(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})\big[(\partial_{+\dot{a}}\mathfrak{c}^C)V_+{}^{\dot{a}E}\big] &= +(\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E) + 2(\partial_{+\dot{a}}\mathfrak{c}^C)\bar{\lambda}^{\dot{a}E},\\
(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})\big[V_{+\dot{a}}{}^C(\partial_+{}^{\dot{a}}\mathfrak{c}^E)\big] &= -(\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E) + 2\bar{\lambda}^{\dot{a}C}(\partial_{+\dot{a}}\mathfrak{c}^E).
\end{aligned}
$$

For the superpotential part, $P_{\mathrm{ac},0} F^L = \frac{1}{3}\bar{F}^{\ddagger L} - \frac{\mathrm{i}\sqrt{2}}{3}\psi_+{}^L$ by (4.17), so $(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})P_{\mathrm{ac},0}(F^L) = \frac{1}{3}F^L + \frac{2}{3}F^L = F^L$, and $(Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})\bar{\phi}_N = 0$.

$$
\begin{align}
P_{\mathrm{ac},0}\psi_-{}^I &= \tfrac{\mathrm{i}}{\sqrt{2}}\phi^I,\quad
P_{\mathrm{ac},0}\phi^\ddagger_I = \tfrac{\mathrm{i}}{\sqrt{2}}\psi^{\ddagger -}{}_I,\quad
P_{\mathrm{ac},0} F^I = \tfrac{1}{3}\bar{F}^{\ddagger I} - \tfrac{\mathrm{i}\sqrt{2}}{3}\psi_+{}^I, \\
P_{\mathrm{ac},0}\bar{F}_I &= \tfrac{1}{3}F^\ddagger_I,\quad
P_{\mathrm{ac},0}\psi^{\ddagger +}{}_I = \tfrac{\mathrm{i}\sqrt{2}}{3}F^\ddagger_I, \tag{4.17} \\
P_{\mathrm{ac},0}\bar{\lambda}_{\dot{a}}{}^A &= -\tfrac{1}{2}V_{+\dot{a}}{}^A,\quad
P_{\mathrm{ac},0} V^{\ddagger +\dot{a}}{}_A = -\tfrac{1}{2}\bar{\lambda}^{\ddagger\dot{a}}{}_A,\quad
P_{\mathrm{ac},0} D^A = -\lambda_+{}^A,\quad
P_{\mathrm{ac},0} B'_A = \mathfrak{c}'_A, \\
P_{\mathrm{ac},0}\lambda^{\ddagger +}{}_A &= \kappa_{AB}\lambda_+{}^B + D^\ddagger_A,\quad
P_{\mathrm{ac},0}\mathfrak{c}'^{\ddagger A} = -\kappa^{AB}B'^\ddagger_B, \tag{4.18}
\end{align}
$$

Applying the free differential to (5.12) gives

$$
\begin{aligned}
  h_I{}^J(t) &= -\frac{\mathrm{i}\sqrt{2}\,g^2}{64\pi^2}\,\textcolor{#a3271f}{(1 - t)}\,(t_C)^K{}_I(t_E)^J{}_K\Big[\big(\tfrac{1}{2} + \log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\mathfrak{c}^C)V_+{}^{\dot{a}E} - \big(\tfrac{1}{2} - \log\tfrac{3}{2}\big)V_{+\dot{a}}{}^C(\partial_+{}^{\dot{a}}\mathfrak{c}^E)\Big]\\
  &\quad + \frac{\mathrm{i}\sqrt{2}}{16\pi^2}\,\textcolor{#a3271f}{(1 - t)^2}\big(\!\log\tfrac{3}{2}\big)\,W_{ILM}\overline{W}^{JMN}\,P_{\mathrm{ac},0}(F^L)\,\bar{\phi}_N,
  \end{aligned} \tag{5.12}
$$

$$
\begin{aligned}
(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})\,h_I{}^J(0) &= -\frac{\mathrm{i}\sqrt{2}\,g^2}{64\pi^2}(t_C)^K{}_I(t_E)^J{}_K\Big[(\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E) + \big(1 + 2\log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\mathfrak{c}^C)\bar{\lambda}^{\dot{a}E}\\
&\qquad - \big(1 - 2\log\tfrac{3}{2}\big)\bar{\lambda}^{\dot{a}C}(\partial_{+\dot{a}}\mathfrak{c}^E)\Big] + \frac{\mathrm{i}\sqrt{2}}{16\pi^2}\big(\!\log\tfrac{3}{2}\big)W_{ILM}\overline{W}^{JMN}F^L\bar{\phi}_N .
\end{aligned}
$$

Multiply by $-J$. The first term gives $-\Theta_{\mathrm{split},I}{}^J$ by (5.6), the gauginos give the $\Theta_{\mathrm{std},I}{}^J$ bracket with coefficients $\frac{1}{4}(1 \pm 2\log\frac{3}{2})$, and the last gives (5.11).

$$
\Theta_{\mathrm{split},I}{}^J := -J\,\frac{\mathrm{i}\sqrt{2}\,g^2}{64\pi^2}\,(t_C)^K{}_I(t_E)^J{}_K\,\big(\partial_{+\dot{a}}\mathfrak{c}^C\big)\big(\partial_+{}^{\dot{a}}\mathfrak{c}^E\big), \tag{5.6}
$$

$$
\begin{align}
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},\bar{\phi}}) &= +\mathcal{C}_{I,CE}{}^J\Big[\tfrac{1}{6}(\partial_{+\dot{a}}\mathfrak{c}^C)\bar{\lambda}^{\dot{a}E} + \big(\tfrac{1}{12} - \tfrac{1}{2}\log\tfrac{3}{2}\big)\mathfrak{c}^C(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}E})\Big], \tag{5.7} \\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathrm{QME},\phi}) &= +\mathcal{C}_{I,CE}{}^J\Big[\big(\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\mathfrak{c}^C)\bar{\lambda}^{\dot{a}E} + \big(\!-\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)\mathfrak{c}^C(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}E})\Big], \tag{5.8} \\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathrm{QME},\bar{\psi}}) &= +\mathcal{C}_{I,CE}{}^J\Big[\big(\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}C})\mathfrak{c}^E + \big(\!-\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)\bar{\lambda}^{\dot{a}C}(\partial_{+\dot{a}}\mathfrak{c}^E)\Big], \tag{5.9} \\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+}) &= -\mathcal{C}_{I,CE}{}^J\Big[\big(\tfrac{1}{12} + \tfrac{1}{2}\log\tfrac{3}{2}\big)(\partial_{+\dot{a}}\bar{\lambda}^{\dot{a}C})\mathfrak{c}^E + \tfrac{1}{6}\bar{\lambda}^{\dot{a}C}(\partial_{+\dot{a}}\mathfrak{c}^E)\Big], \tag{5.10} \\
\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}) &= -J\,\frac{\mathrm{i}\sqrt{2}}{16\pi^2}\big(\!\log\tfrac{3}{2}\big)\,W_{ILM}\overline{W}^{JMN}\,F^L\bar{\phi}_N, \tag{5.11}
\end{align}
$$

Since $|J| = 1$, $-J(Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})h = (Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})(Jh)$, which proves $\Theta_{\mathrm{std},I}{}^J = \Theta_{\mathrm{split},I}{}^J + (Q_{\mathrm{BV}} + \delta_{\mathrm{susy}})\mathcal{H}_{\mathrm{Kon},I}{}^J(0)$ with $\mathcal{H}_{\mathrm{Kon},I}{}^J = J\,h_I{}^J$.

Finally $\pi(\bar{\lambda}_{\dot{a}}{}^A) = -\frac{1}{2}\partial_{+\dot{a}}\mathfrak{c}^{(0)A}$, $\pi(F^L) = 0$ and $\partial_{+\dot{a}}\partial_+{}^{\dot{a}} = 0$ give $\pi(\Theta_{\mathrm{std},I}{}^J) = -\frac{1}{4}\mathcal{C}_{I,CE}{}^J(\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E) = \Theta_{\mathrm{split},I}{}^J$, the two logarithms cancelling in the projection.

*Split-gauge line factors.*

At $t = t' = 1$ the chiral lines are, by Table 4.2,

$$
\begin{gathered}
P_t(\bar{\phi}_I, \bar{\psi}^{\ddagger\dot{b}K})(k) = +\frac{\textcolor{#a3271f}{t}}{\sqrt{2}}\,\delta_I{}^Kk_+{}^{\dot{b}}\mathcal{D},\\
P_t(\psi_+{}^K, \bar{\psi}_{\dot{b}L})(k) = -\mathrm{i}\big(1 - \tfrac{2}{3}\textcolor{#a3271f}{t}\big)\delta^K{}_Lk_{+\dot{b}}\mathcal{D},\qquad
P_t(\bar{F}^{\ddagger K}, \bar{\psi}_{\dot{b}L})(k) = +\frac{\sqrt{2}}{3}\textcolor{#a3271f}{t}\,\delta^K{}_Lk_{+\dot{b}}\mathcal{D},
\end{gathered}
$$

The BRST vertices on $\bar{\phi}$, $\bar{\psi}$, $\psi_+$ or $\bar{F}$ leave the uncut contraction $k_{a,+\dot{b}}\,k_{b,+}{}^{\dot{b}}$ (Figure 5.1(b)).

With $\widetilde{\mathcal{C}}_{I,CE}{}^J := -J\,\frac{\mathrm{i} g^2}{\sqrt{2}}(t_C)^K{}_I(t_E)^J{}_K\,\mathfrak{c}^C(p_1)\mathfrak{c}^E(p_2)$, at $t = 1$,

$$
\begin{aligned}
\mathcal{I}_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+}; L) &= +\tfrac{1}{3}\widetilde{\mathcal{C}}_{I,CE}{}^J\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,k_{1,+\dot{b}}k_{2,+}{}^{\dot{b}}\,\mathcal{D}_{\varepsilon,L}(k_1)\mathcal{D}_{\varepsilon,L}(k_2)\check{K}_\varepsilon(k_3),\\
\mathcal{I}_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F}^\ddagger}; L) &= +\tfrac{2}{3}\widetilde{\mathcal{C}}_{I,CE}{}^J\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,k_{1,+\dot{b}}k_{2,+}{}^{\dot{b}}\,\mathcal{D}_{\varepsilon,L}(k_1)\mathcal{D}_{\varepsilon,L}(k_2)\check{K}_\varepsilon(k_3),\\
\mathcal{I}_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}}; L) &= -\widetilde{\mathcal{C}}_{I,CE}{}^J\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,k_{1,+\dot{b}}k_{3,+}{}^{\dot{b}}\,\mathcal{D}_{\varepsilon,L}(k_1)\check{K}_\varepsilon(k_2)\mathcal{D}_{\varepsilon,L}(k_3),\\
\mathcal{I}_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi}}; L) &= +\widetilde{\mathcal{C}}_{I,CE}{}^J\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,k_{2,+\dot{b}}k_{3,+}{}^{\dot{b}}\,\check{K}_\varepsilon(k_1)\mathcal{D}_{\varepsilon,L}(k_2)\mathcal{D}_{\varepsilon,L}(k_3).
\end{aligned} \tag{5.20}
$$

*Contraction of the two spinor numerators.*

Under the shift of Step 0, $k_{a,+\dot{b}}\,k_{b,+}{}^{\dot{b}} = q'_{+\dot{b}}\,q'_+{}^{\dot{b}} + q'_{+\dot{b}}\,k^{*\dot{b}}_{b,+} + k^*_{a,+\dot{b}}\,q'_+{}^{\dot{b}} + k^*_{a,+\dot{b}}\,k^{*\dot{b}}_{b,+}$.

Skew symmetry removes the first term, $q'$ parity the middle terms. The remaining determinant (5.16) cancels one $\tau_{\mathrm{tot}}$.

$$
k_1^* = \frac{(\tau_2+\tau_3)p_1 + \tau_3p_2}{\tau_{\mathrm{tot}}},\qquad
k_2^* = \frac{-\tau_1p_1 + \tau_3p_2}{\tau_{\mathrm{tot}}},\qquad
k_3^* = \frac{-\tau_1p_1 - (\tau_1+\tau_2)p_2}{\tau_{\mathrm{tot}}}. \tag{5.16}
$$

$$
k^*_{2,+\dot{b}}\,k^{*\dot{b}}_{3,+} = +\frac{\tau_1}{\tau_{\mathrm{tot}}}\,p_{1,+\dot{b}}\,p_{2,+}{}^{\dot{b}},\qquad
k^*_{1,+\dot{b}}\,k^{*\dot{b}}_{3,+} = -\frac{\tau_2}{\tau_{\mathrm{tot}}}\,p_{1,+\dot{b}}\,p_{2,+}{}^{\dot{b}},\qquad
k^*_{1,+\dot{b}}\,k^{*\dot{b}}_{2,+} = +\frac{\tau_3}{\tau_{\mathrm{tot}}}\,p_{1,+\dot{b}}\,p_{2,+}{}^{\dot{b}}. \tag{5.21}
$$

Factor $\tau_m$ removes the $\tau_m = 0$ contact in each graph and the integral contains no $\log\frac{3}{2}$.

At $\tau_m = \varepsilon$ rescaling gives $\frac{\tau_m}{16\pi^2\tau_{\mathrm{tot}}^3}\mathrm{d}\tau_a\mathrm{d}\tau_b = \frac{1}{16\pi^2}\frac{\mathrm{d} u\,\mathrm{d} v}{(1+u+v)^3}$, tending to $\frac{1}{16\pi^2}\cdot\frac{1}{6} = \frac{1}{96\pi^2}$ by (5.19), since $\mathrm{e}^{-\Delta_\varepsilon}$ tends to $1$.

$$
\begin{aligned}
\int_1^\infty\!\mathrm{d} u\int_1^\infty\!\frac{\mathrm{d} v}{(1+u+v)^3} &= \int_1^\infty\frac{\mathrm{d} u}{2(2+u)^2} = \frac{1}{6},\\
\int_1^\infty\!\mathrm{d} u\int_1^\infty\!\Big[\frac{1}{(1+u+v)^2} - \frac{1}{(u+v)^2}\Big]\mathrm{d} v &= \int_1^\infty\Big[\frac{1}{2+u} - \frac{1}{1+u}\Big]\mathrm{d} u = -\log\frac{3}{2},\\
\int_1^\infty\!\mathrm{d} u\int_1^\infty\!\Big[\frac{v}{(1+u+v)^3} - \frac{v}{(u+v)^3}\Big]\mathrm{d} v &= \int_1^\infty\Big[\frac{3+u}{2(2+u)^2} - \frac{2+u}{2(1+u)^2}\Big]\mathrm{d} u = -\frac{1}{2}\log\frac{3}{2} - \frac{1}{12}.
\end{aligned} \tag{5.19}
$$

The signs of (5.20) and (5.21) combine into the positive weights $(\frac{1}{3}, \frac{2}{3}, 1, 1)\cdot\frac{1}{96\pi^2}\,\widetilde{\mathcal{C}}_{I,CE}{}^J\,p_{1,+\dot{b}}\,p_{2,+}{}^{\dot{b}}$.

> **Split gauge.** Cut on $k_3$.

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+}$ in the split gauge.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-gs-04.png)

$$
\begin{aligned}
I_1&=-\mathrm i g\,\mathfrak c^{C}\bar\psi_{\dot b\,K}(t_C)^{K}{}_{I}\bar\psi^{\ddagger\dot b\,I},\\
I_2&=+\mathrm i g\,\mathfrak c^{E}(t_E)^{J}{}_{K}\psi_+^{K}\psi^{\ddagger+}_{J}.
\end{aligned}
$$

The $\bar\phi,\bar\psi^\ddagger$ and $\psi_+,\bar\psi$ lines carry $(k_1)_+{}^{\dot b}/\sqrt2$ at $k_1$ and $-\mathrm i(k_2)_{+\dot b}/3$ at $k_2$.

$$
(-\mathrm i g)(+\mathrm i g)\tfrac1{\sqrt2}(-\tfrac{\mathrm i}3)=-\tfrac{\mathrm i g^2}{3\sqrt2}.
$$

$$
\begin{aligned}\mathcal{I}_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+}; L) &= -\tfrac{1}{3}J\,\frac{\mathrm i g^2}{\sqrt2}(t_E)^J{}_K(t_C)^K{}_I\,\mathfrak c^C(p_1)\mathfrak c^E(p_2)\\[-2pt]&\quad{}\times\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,k_{1,+\dot{b}}k_{2,+}{}^{\dot{b}}\,\mathcal{D}_{\varepsilon,L}(k_1)\mathcal{D}_{\varepsilon,L}(k_2)\check{K}_\varepsilon(k_3)\\
k^*_{1,+\dot b}k^*_{2,+}{}^{\dot b} &=+\tau_3/\tau_{\rm tot}\,p_{1,+\dot b}p_{2,+}{}^{\dot b},\\
\mathcal A(\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+})&=\frac13\,\frac{1/6}{1/2}\,\Theta_{\mathrm{split},I}{}^J=\frac{1}{9}\Theta_{\mathrm{split},I}{}^J.\end{aligned}
$$

> **Split gauge.** Cut on $k_3$.

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F}^\ddagger}$ in the split gauge.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-gs-03.png)

$$
\begin{aligned}
I_1&=-\mathrm i g\,\mathfrak c^{C}\bar\psi_{\dot b\,K}(t_C)^{K}{}_{I}\bar\psi^{\ddagger\dot b\,I},\\
I_2&=-\mathrm i g\,\mathfrak c^{E}\bar F_{J}(t_E)^{J}{}_{K}\bar F^{\ddagger K}.
\end{aligned}
$$

The $\bar\phi,\bar\psi^\ddagger$ and $\bar F^\ddagger,\bar\psi$ lines carry $(k_1)_+{}^{\dot b}/\sqrt2$ at $k_1$ and $\sqrt2(k_2)_{+\dot b}/3$ at $k_2$. The $\bar F^\ddagger$ input contributes $-\mathrm i\sqrt2$.

$$
(-1)(-\mathrm i g)^2(-\mathrm i\sqrt2)\tfrac1{\sqrt2}\tfrac{\sqrt2}3=-\tfrac{2\mathrm i g^2}{3\sqrt2}.
$$

$$
\begin{aligned}\mathcal{I}_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F}^\ddagger}; L) &= -\tfrac{2}{3}J\,\frac{\mathrm i g^2}{\sqrt2}(t_E)^J{}_K(t_C)^K{}_I\,\mathfrak c^C(p_1)\mathfrak c^E(p_2)\\[-2pt]&\quad{}\times\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,k_{1,+\dot{b}}k_{2,+}{}^{\dot{b}}\,\mathcal{D}_{\varepsilon,L}(k_1)\mathcal{D}_{\varepsilon,L}(k_2)\check{K}_\varepsilon(k_3)\\
k^*_{1,+\dot b}k^*_{2,+}{}^{\dot b} &=+\tau_3/\tau_{\rm tot}\,p_{1,+\dot b}p_{2,+}{}^{\dot b},\\
\mathcal A(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F}^\ddagger})&=\frac23\,\frac{1/6}{1/2}\,\Theta_{\mathrm{split},I}{}^J=\frac{2}{9}\Theta_{\mathrm{split},I}{}^J.\end{aligned}
$$

> **Split gauge.** Cut on $k_2$.

![$\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}}$ in the split gauge.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-gs-02.png)

$$
\begin{aligned}
I_1&=-\mathrm i g\,\mathfrak c^{C}\bar\psi_{\dot b\,K}(t_C)^{K}{}_{I}\bar\psi^{\ddagger\dot b\,I},\\
I_2&=-\mathrm i g\,\mathfrak c^{E}\bar\psi_{\dot b\,J}(t_E)^{J}{}_{K}\bar\psi^{\ddagger\dot b\,K}.
\end{aligned}
$$

The $\bar\phi,\bar\psi^\ddagger$ line at $k_1$ carries $(k_1)_+{}^{\dot b}/\sqrt2$. The completed $\hat\psi_+,\bar\psi$ line at $k_3$ carries $-\mathrm i(k_3)_{+\dot b}$.

$$
(-\mathrm i g)^2\tfrac1{\sqrt2}(-\mathrm i)=+\tfrac{\mathrm i g^2}{\sqrt2}.
$$

$$
\begin{aligned}\mathcal{I}_\varepsilon(\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}}; L) &= +J\,\frac{\mathrm i g^2}{\sqrt2}(t_E)^J{}_K(t_C)^K{}_I\,\mathfrak c^C(p_1)\mathfrak c^E(p_2)\\[-2pt]&\quad{}\times\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,k_{1,+\dot{b}}k_{3,+}{}^{\dot{b}}\,\mathcal{D}_{\varepsilon,L}(k_1)\check{K}_\varepsilon(k_2)\mathcal{D}_{\varepsilon,L}(k_3)\\
k^*_{1,+\dot b}k^*_{3,+}{}^{\dot b} &=-\tau_2/\tau_{\rm tot}\,p_{1,+\dot b}p_{2,+}{}^{\dot b},\\
\mathcal A(\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}})&=1\,\frac{1/6}{1/2}\,\Theta_{\mathrm{split},I}{}^J=\frac{1}{3}\Theta_{\mathrm{split},I}{}^J.\end{aligned}
$$

> **Split gauge.** Cut on $k_1$.

![$\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi}}$ in the split gauge.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-graph-g-be-gs-01.png)

$$
\begin{aligned}
I_1&=-\mathrm i g\,\mathfrak c^{C}\bar\phi_{K}(t_C)^{K}{}_{I}\bar\phi^{\ddagger I},\\
I_2&=-\mathrm i g\,\mathfrak c^{E}\bar\psi_{\dot b\,J}(t_E)^{J}{}_{K}\bar\psi^{\ddagger\dot b\,K}.
\end{aligned}
$$

The $\bar\phi,\bar\psi^\ddagger$ line at $k_2$ carries $(k_2)_+{}^{\dot b}/\sqrt2$. The completed $\hat\psi_+,\bar\psi$ line at $k_3$ carries $-\mathrm i(k_3)_{+\dot b}$.

$$
(-1)(-\mathrm i g)^2\tfrac1{\sqrt2}(-\mathrm i)=-\tfrac{\mathrm i g^2}{\sqrt2}.
$$

$$
\begin{aligned}\mathcal{I}_\varepsilon(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi}}; L) &= -J\,\frac{\mathrm i g^2}{\sqrt2}(t_E)^J{}_K(t_C)^K{}_I\,\mathfrak c^C(p_1)\mathfrak c^E(p_2)\\[-2pt]&\quad{}\times\!\int\!\tfrac{\mathrm{d}^4q}{(2\pi)^4}\,k_{2,+\dot{b}}k_{3,+}{}^{\dot{b}}\,\check{K}_\varepsilon(k_1)\mathcal{D}_{\varepsilon,L}(k_2)\mathcal{D}_{\varepsilon,L}(k_3)\\
k^*_{2,+\dot b}k^*_{3,+}{}^{\dot b} &=+\tau_1/\tau_{\rm tot}\,p_{1,+\dot b}p_{2,+}{}^{\dot b},\\
\mathcal A(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi}})&=1\,\frac{1/6}{1/2}\,\Theta_{\mathrm{split},I}{}^J=\frac{1}{3}\Theta_{\mathrm{split},I}{}^J.\end{aligned}
$$

$$
\left(\tfrac19+\tfrac29+\tfrac13+\tfrac13\right)\Theta_{\mathrm{split},I}{}^J=\Theta_{\mathrm{split},I}{}^J.
$$

> Proof (continued).

Since $p_{1,+\dot{b}}\,p_{2,+}{}^{\dot{b}}\mathfrak{c}^C(p_1)\mathfrak{c}^E(p_2) \mapsto (\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E)$ and $\frac{1}{\sqrt{2}}\cdot\frac{1}{96\pi^2} = \frac{1}{3}\cdot\frac{\sqrt{2}}{64\pi^2}$, one has $\frac{1}{96\pi^2}\widetilde{\mathcal{C}}_{I,CE}{}^J\,p_{1,+\dot{b}}\,p_{2,+}{}^{\dot{b}} = \frac{1}{3}\Theta_{\mathrm{split},I}{}^J$, and the four amplitudes are $(\frac{1}{9}, \frac{2}{9}, \frac{1}{3}, \frac{1}{3})\Theta_{\mathrm{split},I}{}^J$, which is (5.13).

*Physical supercharge.*

The free differential annihilates $\bar{\lambda}$, which gives (5.15).

$$
-\frac{\mathrm{i}\sqrt{2}\,g^2}{32\pi^2}\operatorname{tr}_\mathcal{R}\big((\partial_{+\dot{a}}\mathfrak{c})\bar{\lambda}^{\dot{a}}\big) - \frac{\mathrm{i}\sqrt{2}\,g^2}{16\pi^2}\operatorname{tr}_\mathcal{R}\big(\bar{\lambda}_{\dot{a}}\bar{\lambda}^{\dot{a}}\big) = (Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})\Big(\frac{\mathrm{i}\sqrt{2}\,g^2}{32\pi^2}\operatorname{tr}_\mathcal{R}\big(V_{+\dot{a}}\bar{\lambda}^{\dot{a}}\big)\Big), \tag{5.15}
$$

Since $s_0$ is odd and $|J| = 1$, the $J$-coefficient of $\Theta$ is $-s_1\mathcal{O}$.

On the trace, the two gauges give

$$
s_1^{\mathrm{std}}\mathcal{O}_{\mathrm{Kon}} = -\frac{\mathrm{i}\sqrt{2}\,g^2}{32\pi^2}\operatorname{tr}_\mathcal{R}\big((\partial_{+\dot{a}}\mathfrak{c})\bar{\lambda}^{\dot{a}}\big),\qquad
s_1^{\mathrm{split}}\mathcal{O}_{\mathrm{Kon}} = \frac{\mathrm{i}\sqrt{2}\,g^2}{64\pi^2}\operatorname{tr}_\mathcal{R}(t_Ct_E)(\partial_{+\dot{a}}\mathfrak{c}^C)(\partial_+{}^{\dot{a}}\mathfrak{c}^E).
$$

In standard gauge $s_0\,\delta\mathcal{O}_1$ cancels the first term of (5.15), leaving $+\frac{\mathrm{i}\sqrt{2}\,g^2}{16\pi^2}\operatorname{tr}_\mathcal{R}(\bar{\lambda}_{\dot{a}}\bar{\lambda}^{\dot{a}})$. On both split legs $\partial_{+\dot{a}}\mathfrak{c} \mapsto -2\bar{\lambda}_{\dot{a}}$ gives $Q_1$.

$$
-\frac{\mathrm{i}\sqrt{2}\,g^2}{32\pi^2}\operatorname{tr}_\mathcal{R}\big((\partial_{+\dot{a}}\mathfrak{c})\bar{\lambda}^{\dot{a}}\big) - \frac{\mathrm{i}\sqrt{2}\,g^2}{16\pi^2}\operatorname{tr}_\mathcal{R}\big(\bar{\lambda}_{\dot{a}}\bar{\lambda}^{\dot{a}}\big) = (Q_{\mathrm{BV}}+\delta_{\mathrm{susy}})\Big(\frac{\mathrm{i}\sqrt{2}\,g^2}{32\pi^2}\operatorname{tr}_\mathcal{R}\big(V_{+\dot{a}}\bar{\lambda}^{\dot{a}}\big)\Big), \tag{5.15}
$$

The classical term $Q_0(\bar{\phi}_I\psi_+{}^I) = -\mathrm{i}\sqrt{2}\,\bar{\phi}_I\partial^I\overline{W}$ is (4.7) at $\mathfrak{c} = \varphi^\ddagger = 0$.

## 5.4 The diagrams along $t$ and $t'$

All internal lines take their matter values at $t = 1$, independently of $t'$ (Table 4.2).

For $0

$$
\begin{gathered}
\mathcal{A}_t\big(\Gamma^{\mathrm{std}}_{c} + \Gamma^{\bar{F}^\ddagger}_{c}(t)\big) = \textcolor{#a3271f}{(1 - t)}\,\mathcal{A}(\Gamma^{\mathrm{std}}_{c}),\qquad
c \in \big\{(\mathcal{O},\bar{\phi}),\, (\mathrm{QME},\phi),\, (\mathrm{QME},\bar{\psi}),\, (\mathcal{O},\psi_+)\big\},\\
\mathcal{A}_t\big(\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}\big) = \textcolor{#a3271f}{(1 - t)^2}\,\mathcal{A}\big(\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}\big).
\end{gathered} \tag{5.22}
$$

Open-index log $\textcolor{#a3271f}{(1-t)}\big(\pm\frac{1}{2}\log\frac{3}{2}\big)$ multiplies $[t_E, t_C]^J{}_I$. Its trace vanishes for every $t$.

For two ghost outputs $\mathfrak{c}^C(p_1)\mathfrak{c}^E(p_2)$, the four line products relative to $t = 1$ carry $\textcolor{#a3271f}{t}\cdot 3(1 - \frac{2}{3}\textcolor{#a3271f}{t})$, $\textcolor{#a3271f}{t}\cdot \textcolor{#a3271f}{t}$, $\textcolor{#a3271f}{t}$ and $\textcolor{#a3271f}{t}$.

$$
\begin{aligned}
\mathcal{A}_t(\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+}) &= \tfrac{1}{9}\textcolor{#a3271f}{t(3 - 2t)}\,\Theta_{\mathrm{split},I}{}^J,&\qquad
\mathcal{A}_t(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F}^\ddagger}) &= \tfrac{2}{9}\textcolor{#a3271f}{t^2}\,\Theta_{\mathrm{split},I}{}^J,\\
\mathcal{A}_t(\Gamma^{\mathrm{split}}_{\mathrm{QME},\bar{\psi}}) &= \tfrac{1}{3}\textcolor{#a3271f}{t}\,\Theta_{\mathrm{split},I}{}^J,&\qquad
\mathcal{A}_t(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{\phi}}) &= \tfrac{1}{3}\textcolor{#a3271f}{t}\,\Theta_{\mathrm{split},I}{}^J.
\end{aligned} \tag{5.23}
$$

The terms $\mp\frac{2}{9}\textcolor{#a3271f}{t^2}$ cancel in $\mathcal{A}_t(\Gamma^{\mathrm{split}}_{\mathcal{O},\psi_+}) + \mathcal{A}_t(\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F}^\ddagger}) = \frac{1}{3}\textcolor{#a3271f}{t}\,\Theta_{\mathrm{split},I}{}^J$, so the total is

$$
\Theta_{t,I}{}^J = \textcolor{#a3271f}{(1 - t)}\,\Theta_{\mathrm{std},I}{}^J\big|_{g^2} + \textcolor{#a3271f}{(1 - t)^2}\,\mathcal{A}\big(\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}}\big) + \textcolor{#a3271f}{t}\,\Theta_{\mathrm{split},I}{}^J,
$$

constant in $t'$.

The factors $\textcolor{#a3271f}{(1-t)}$ and $\textcolor{#a3271f}{(1-t)^2}$ in $\mathcal{H}_{\mathrm{Kon},I}{}^J(t)$ give (5.14) by Proposition 5.2. At $W = \overline{W} = 0$ symmetric $\operatorname{tr}_\mathcal{R}(t_Ct_E)$ adds both gauge terms of (5.12). The $\log\frac{3}{2}$ constants cancel, leaving primitive $h_I{}^I(t) = -\frac{\mathrm{i}\sqrt{2}\,g^2}{64\pi^2}\textcolor{#a3271f}{(1-t)}\operatorname{tr}_\mathcal{R}\big((\partial_{+\dot{a}}\mathfrak{c})V_+{}^{\dot{a}}\big)$.[8]

> [8] The record of the Konishi graphs evaluates (5.7)–(5.11), (5.13), (5.22)–(5.23), both components of $\hat{\psi}_+$ on $k_3$, and (5.14) at symbolic $t$.
