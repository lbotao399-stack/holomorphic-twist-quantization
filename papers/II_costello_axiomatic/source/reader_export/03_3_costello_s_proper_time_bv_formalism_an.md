# 3 Costello’s proper-time BV formalism and the computation of $s_n$

Costello’s gauge-fixed propagator transports the master equation to finite scale [6, 7].

The regulated line (§3.1) transports the master equation (§3.2) and insertion (§3.3), yielding $s_n\mathcal{O}$ (§3.4).[1]

> [1] See the repository chapter for derivations.

## 3.1 Proper-time regularization and the gauge-fixing operator

Cut the Schwinger integral $\frac{1}{p^2} = \int_0^\infty\mathrm{e}^{-\tau p^2}\mathrm{d}\tau$ to $[\varepsilon, L]$:

$$
\mathcal{D}_{\varepsilon,L}(p) := \int_\varepsilon^L \mathrm{e}^{-\tau p^2}\,\mathrm{d}\tau = \frac{\mathrm{e}^{-\varepsilon p^2} - \mathrm{e}^{-L p^2}}{p^2} \;\xrightarrow[\varepsilon\to 0^+,\;L\to\infty]{}\; \frac{1}{p^2}. \tag{3.1}
$$

Take $\varepsilon$ to $0^+$ at fixed Wilsonian scale $L$.[2]

> [2] Set $\tau_{\mathrm{tot}} = \tau_1 + \tau_2$ and $x = \tau_1/\tau_{\mathrm{tot}}$. Gaussian integration sends $\frac{1}{k^2(k+p)^2} = \int_0^\infty\!\int_0^\infty\mathrm{d}\tau_1\mathrm{d}\tau_2\,\mathrm{e}^{-\tau_1k^2 - \tau_2(k+p)^2}$ to $\int_0^1\mathrm{d} x\int_0^\infty\tau_{\mathrm{tot}}\mathrm{d}\tau_{\mathrm{tot}}\,(4\pi\tau_{\mathrm{tot}})^{-d/2}\mathrm{e}^{-\tau_{\mathrm{tot}}x(1-x)p^2}$, with $x$ the first line’s proper-time fraction.

> On graded fields and antifields $\mathscr{E}$ use the odd pairing $\omega_{\mathrm{BV}}$ of (2.1) and split $S = S_{\mathrm{free}} + S_{\mathrm{int}}$.

$$
\{F, G\} := \sum_{\substack{\Lambda\\\mathrm{fields}}}\int\mathrm{d}^4x\,\Big(\frac{\delta_r F}{\delta\Phi^\ddagger_\Lambda}\frac{\delta_l G}{\delta\Phi^\Lambda} - \frac{\delta_r F}{\delta\Phi^\Lambda}\frac{\delta_l G}{\delta\Phi^\ddagger_\Lambda}\Big),\qquad
\Delta_{\mathrm{BV}} := \sum_{\substack{\Lambda\\\mathrm{fields}}}(-1)^{|\Phi^\Lambda|+1}\int\mathrm{d}^4x\,\frac{\delta_l}{\delta\Phi^\Lambda(x)}\frac{\delta_l}{\delta\Phi^\ddagger_\Lambda(x)}, \tag{2.1}
$$

The free differential is $Q_{\mathrm{BV}} := \{S_{\mathrm{free}}, -\}$. For a scalar, $S_{\mathrm{free}} = \frac{1}{2}\int\phi(-\nabla^2)\phi$ and $Q_{\mathrm{BV}}\phi^\ddagger = -(-\nabla^2)\phi$ give the solution space $H^0(\mathscr{E}, Q_{\mathrm{BV}}) = \ker(-\nabla^2)$.

Its nilpotence $Q_{\mathrm{BV}}^2 = 0$ requires gauge fixing.

A gauge fermion $\Psi(\varphi)$ selects the Lagrangian slice $\mathcal{L}_\Psi = \{\varphi^\ddagger_\Lambda = \delta_l\Psi/\delta\varphi^\Lambda\}$, with $\omega_{\mathrm{BV}}$ vanishing there and gauge-fixed action $S|_{\mathcal{L}}$.

The odd gauge-fixing operator $Q^{\mathrm{GF}} : \mathscr{E} \to \mathscr{E}$ has degree $-1$ and satisfies

$$
(Q^{\mathrm{GF}})^2 = 0,\qquad
\{Q^{\mathrm{GF}} z_1, z_2\} + (-1)^{|z_1|}\{z_1, Q^{\mathrm{GF}} z_2\} = 0,\qquad
[Q_{\mathrm{BV}}, Q^{\mathrm{GF}}] = (-\nabla^2)\,\mathbf{1}_{\mathscr{E}}, \tag{3.2}
$$

Its nonzero-mode image is $\mathcal{L}$.

In unshifted BV coordinates the gauge enters through $Q^{\mathrm{GF}}$.

Restrict $S_{\mathrm{free}}$ to $\mathcal{L}_\Psi$. Conjugating the cofactor inverse of $H_\Psi$ by $E_\Psi := \mathrm{e}^{\{-,\Psi\}}$ gives

$$
Q^{\mathrm{GF}} = E_\Psi^{-1}Q^{\mathrm{GF}}_{\mathrm{sh}}E_\Psi,\qquad
Q^{\mathrm{GF}}_{\mathrm{sh}}\varphi^\Lambda = -(-\nabla^2)\big(H_\Psi^{-1}\big)^{\Lambda\Sigma}\varphi^\ddagger_\Sigma,\qquad
Q^{\mathrm{GF}}_{\mathrm{sh}}\varphi^\ddagger_\Lambda = 0 . \tag{3.3}
$$

At $\sigma = 0$, insert the Lorenz–Feynman fermion $\Psi_{\mathrm{LF}} = -\int\mathfrak{c}'_A(\partial^\mu V_\mu{}^A + \frac{1}{2}\kappa^{AB}B'_B)$ in (3.3) to obtain $Q^{\mathrm{GF}}_{\mathrm{LF}}$ (§4).

## 3.2 Homotopy contraction, Polchinski’s flow and the master equation at finite $L$

With $H = -\nabla^2$ and nonzero-mode projector $\Pi_{H>0}$, the inverse of $Q_{\mathrm{BV}}$ up to harmonic modes is $h = Q^{\mathrm{GF}} H^{-1}\Pi_{H>0} = \int_0^\infty Q^{\mathrm{GF}}\mathrm{e}^{-\tau H}\Pi_{H>0}\,\mathrm{d}\tau$:

$$
Q_{\mathrm{BV}} h + hQ_{\mathrm{BV}} = \operatorname{id}_{\mathscr{E}} - \Pi_{H=0},\qquad
\mathscr{E} = \operatorname{im}(Q_{\mathrm{BV}}\Pi_{H>0}) \oplus \ker H \oplus \mathcal{L}_{>0},\qquad \mathcal{L}_{>0} := \operatorname{im}(Q^{\mathrm{GF}}\Pi_{H>0}), \tag{3.4}
$$

Thus $h$ pairs nonzero modes with the fluctuating slice $\mathcal{L}_{>0}$.

The propagator $P$, with components $P^{\mathsf{AB}}(x,y) = \{\Phi^{\mathsf{A}}(x), h_P\Phi^{\mathsf{B}}(y)\}$, pairs two fields in one functional or one in each of two functionals.

$$
\begin{aligned}
\partial_{P}F &:= \frac{1}{2}\int\mathrm{d}^4x\,\mathrm{d}^4y\;P^{\mathsf{AB}}(x,y)\,\frac{\delta_l}{\delta\Phi^{\mathsf{B}}(y)}\frac{\delta_l F}{\delta\Phi^{\mathsf{A}}(x)},\\
\partial_{P}^{\mathrm{tree}}(F, G) &:= \partial_{P}(FG) - (\partial_{P}F)\,G - F\,(\partial_{P}G) = \int\mathrm{d}^4x\,\mathrm{d}^4y\;\frac{\delta_r F}{\delta\Phi^{\mathsf{A}}(x)}\,P^{\mathsf{AB}}(x,y)\,\frac{\delta_l G}{\delta\Phi^{\mathsf{B}}(y)} .
\end{aligned} \tag{3.5}
$$

For even $F$, $\hbar\partial_{P}\mathrm{e}^{-F/\hbar} = (\frac{1}{2\hbar}\partial_{P}^{\mathrm{tree}}(F,F) - \partial_{P}F)\mathrm{e}^{-F/\hbar}$. Exponentiating gives all contractions with $\hbar P$.

> **Lemma 3.1** (Fibre integration and observable closure).

Assume $H$ has a spectral gap above $\ker H$, that $Q_{\mathrm{BV}}|_{\ker H} = 0$, and that $S$ solves the quantum master equation.

Split $\Phi = \Phi_0 + \Phi_{\mathrm{fl}}$ with $\Phi_0 \in \ker H$, $\Phi_{\mathrm{fl}} \in \mathcal{L}_{>0}$, and set $P(0,\infty) = (h\otimes\operatorname{id})\Omega_{\mathrm{BV}}$.

Then

$$
\int_{\mathcal{L}_{>0}}\!\mathcal{D}\Phi_{\mathrm{fl}}\;\mathrm{e}^{-\frac{1}{\hbar}S_{\mathrm{free}}(\Phi_{\mathrm{fl}}) - \frac{1}{\hbar}S_{\mathrm{int}}(\Phi_0 + \Phi_{\mathrm{fl}})}\,\mathcal{O}(\Phi_0 + \Phi_{\mathrm{fl}})
\;\stackrel{\mathrm{formal}}{=}\;
\Big[\mathrm{e}^{\hbar\partial_{P(0,\infty)}}\big(\mathrm{e}^{-S_{\mathrm{int}}/\hbar}\,\mathcal{O}\big)\Big]_{\Phi = \Phi_0}, \tag{3.6}
$$

$-\hbar\Delta_{\mathrm{BV}}(\mathrm{e}^{-S/\hbar}\mathcal{O}) = \mathrm{e}^{-S/\hbar}\hat{s}\mathcal{O}$ with $\hat{s}\mathcal{O} := \{S, \mathcal{O}\} - \hbar\Delta_{\mathrm{BV}}\mathcal{O}$. Under $\delta\Psi$ the integral of $\mathrm{e}^{-S/\hbar}\mathcal{O}$ varies by $\frac{(-1)^{|\mathcal{O}|}}{\hbar}$ times the integral of $\mathrm{e}^{-S/\hbar}(\hat{s}\mathcal{O})\delta\Psi$.

$\hat{s}$-closed insertions are slice independent. Exact insertions integrate to zero.

> *Proof.*

Orthogonality gives $S_{\mathrm{free}}(\Phi_0 + \Phi_{\mathrm{fl}}) = S_{\mathrm{free}}(\Phi_{\mathrm{fl}})$. The inverse on $\mathcal{L}_{>0}$ is $P(0,\infty)$. Wick contraction gives (3.6).

$$
\int_{\mathcal{L}_{>0}}\!\mathcal{D}\Phi_{\mathrm{fl}}\;\mathrm{e}^{-\frac{1}{\hbar}S_{\mathrm{free}}(\Phi_{\mathrm{fl}}) - \frac{1}{\hbar}S_{\mathrm{int}}(\Phi_0 + \Phi_{\mathrm{fl}})}\,\mathcal{O}(\Phi_0 + \Phi_{\mathrm{fl}})
\;\stackrel{\mathrm{formal}}{=}\;
\Big[\mathrm{e}^{\hbar\partial_{P(0,\infty)}}\big(\mathrm{e}^{-S_{\mathrm{int}}/\hbar}\,\mathcal{O}\big)\Big]_{\Phi = \Phi_0}, \tag{3.6}
$$

Apply $\Delta_{\mathrm{BV}}(AB) = (\Delta_{\mathrm{BV}}A)B + A\Delta_{\mathrm{BV}}B + \{A, B\}$ to $A = \mathrm{e}^{-S/\hbar}$. A slice change shifts antifields by $\delta_l\delta\Psi/\delta\varphi^\Lambda$, and the Lagrangian integral of $\Delta_{\mathrm{BV}}(f\delta\Psi)$ vanishes.

On massless $\mathbb{R}^4$, $P(0,\infty)$ has the infrared pole $1/p^2$. The ultraviolet singularity of $\Delta_{\mathrm{BV}}$ lies at $\tau \to 0^+$.

Regularize both ends of the propagator with $K_\tau = \mathrm{e}^{-\tau H}\Omega_{\mathrm{BV}}$, where $K_\tau \to \Omega_{\mathrm{BV}}\delta^{(4)}(x-y)$ as $\tau \to 0^+$:

$$
P(\varepsilon, L)(x, y) := \int_\varepsilon^L \mathrm{d}\tau\,\big(Q^{\mathrm{GF}}_x \mathrm{e}^{-\tau H_x}\Omega_{\mathrm{BV}}\big)(x, y),\qquad
Q_{\mathrm{BV}} P(\varepsilon,L) + P(\varepsilon,L)Q_{\mathrm{BV}} = \mathrm{e}^{-\varepsilon H} - \mathrm{e}^{-L H}. \tag{3.7}
$$

The bare interaction $S^B_{\mathrm{int},\varepsilon} := S_{\mathrm{int}} + S^{\mathrm{CT}}_{\mathrm{int}}(\varepsilon)$ generates the connected graphs,

$$
S_{\mathrm{int},\varepsilon}[L] := \mathcal{W}\big(P(\varepsilon,L), S^B_{\mathrm{int},\varepsilon}\big),\qquad
\mathcal{W}(P, \mathcal{V}) := -\hbar\log\!\Big(\mathrm{e}^{\hbar\partial_{P}}\mathrm{e}^{-\mathcal{V}/\hbar}\Big), \tag{3.8}
$$

with vertices $-\mathcal{V}$, lines $P$ and weight $\hbar^\ell$ at $\ell$ loops.

At $L$ the effective interaction has integrated modes $p^2L \gtrsim 1$ down to length $\sqrt{L}$.

> Vary $L$ through $[L, L + \mathrm{d} L]$. Equation (3.5) inserts $\dot{P}_L := \partial_LP(\varepsilon,L) = Q^{\mathrm{GF}} K_L$ and gives Polchinski’s flow,

$$
\begin{aligned}
\partial_{P}F &:= \frac{1}{2}\int\mathrm{d}^4x\,\mathrm{d}^4y\;P^{\mathsf{AB}}(x,y)\,\frac{\delta_l}{\delta\Phi^{\mathsf{B}}(y)}\frac{\delta_l F}{\delta\Phi^{\mathsf{A}}(x)},\\
\partial_{P}^{\mathrm{tree}}(F, G) &:= \partial_{P}(FG) - (\partial_{P}F)\,G - F\,(\partial_{P}G) = \int\mathrm{d}^4x\,\mathrm{d}^4y\;\frac{\delta_r F}{\delta\Phi^{\mathsf{A}}(x)}\,P^{\mathsf{AB}}(x,y)\,\frac{\delta_l G}{\delta\Phi^{\mathsf{B}}(y)} .
\end{aligned} \tag{3.5}
$$

$$
\frac{\partial S_{\mathrm{int},\varepsilon}[L]}{\partial L}
= -\frac{1}{2}\partial_{\dot{P}_L}^{\mathrm{tree}}\!\big(S_{\mathrm{int},\varepsilon}[L],\, S_{\mathrm{int},\varepsilon}[L]\big) + \hbar\,\partial_{\dot{P}_L}S_{\mathrm{int},\varepsilon}[L]: \tag{3.9}
$$

sewing two vertices or closing one loop.

Replace the delta function in $\Delta_{\mathrm{BV}}$ by the heat kernel at $\tau$.

$$
\begin{gathered}\Delta_\tau := \sum_{\substack{\Lambda\\\mathrm{fields}}}(-1)^{|\varphi^\Lambda|+1}\int\mathrm{d}^4x\,\mathrm{d}^4y\,K_\tau(x,y)\frac{\delta_l}{\delta\varphi^\Lambda(x)}\frac{\delta_l}{\delta\varphi^\ddagger_\Lambda(y)},\\
\{F, G\}_\tau := (-1)^{|F|}\big(\Delta_\tau(FG) - (\Delta_\tau F)G - (-1)^{|F|}F\Delta_\tau G\big).\end{gathered} \tag{3.10}
$$

Then $\Delta_\tau^2 = [Q_{\mathrm{BV}}, \Delta_\tau] = 0$, $\{-,-\}_\tau \to \{-,-\}$ as $\tau \to 0^+$, and for every even $F$

$$
\big(Q_{\mathrm{BV}} - \hbar\Delta_\tau\big)\mathrm{e}^{-F/\hbar} = -\frac{1}{\hbar}\Big(Q_{\mathrm{BV}} F + \frac{1}{2}\{F, F\}_\tau - \hbar\Delta_\tau F\Big)\mathrm{e}^{-F/\hbar}, \tag{3.11}
$$

The bracket measures the master-equation defect at $\tau$.

> **Proposition 3.2** (BV–RG intertwining identity).

For $0

$$
\begin{aligned}
&\big(Q_{\mathrm{BV}} - \hbar\Delta_L\big)\,\mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}} = \mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}}\,\big(Q_{\mathrm{BV}} - \hbar\Delta_\varepsilon\big),\\[2pt]
&\Big(Q_{\mathrm{BV}} S_{\mathrm{int},\varepsilon}[L] + \tfrac{1}{2}\big\{S_{\mathrm{int},\varepsilon}[L], S_{\mathrm{int},\varepsilon}[L]\big\}_L - \hbar\Delta_L S_{\mathrm{int},\varepsilon}[L]\Big)\mathrm{e}^{-S_{\mathrm{int},\varepsilon}[L]/\hbar}\\
&\qquad = \mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}}\!\left[\Big(Q_{\mathrm{BV}} S^B_{\mathrm{int},\varepsilon} + \tfrac{1}{2}\big\{S^B_{\mathrm{int},\varepsilon}, S^B_{\mathrm{int},\varepsilon}\big\}_\varepsilon - \hbar\Delta_\varepsilon S^B_{\mathrm{int},\varepsilon}\Big)\mathrm{e}^{-S^B_{\mathrm{int},\varepsilon}/\hbar}\right].
\end{aligned} \tag{3.12}
$$

> *Proof.*

The constant-coefficient second-order commutator of $Q_{\mathrm{BV}}$ and $\partial_{P(\varepsilon,L)}$ is determined on $z_1z_2$.

Since $\partial_{P}(z_1z_2) = \{z_1, Pz_2\}$ is constant, Jacobi and (3.7) give $[Q_{\mathrm{BV}}, \partial_{P}](z_1z_2) = -(-1)^{|z_1|}\{z_1, (Q_{\mathrm{BV}} P + PQ_{\mathrm{BV}})z_2\} = -(-1)^{|z_1|}\{z_1, (\mathrm{e}^{-\varepsilon H} - \mathrm{e}^{-LH})z_2\}$, equal to $-(\Delta_\varepsilon - \Delta_L)(z_1z_2)$.

$C := \Delta_L - \Delta_\varepsilon$ commutes with $\partial_{P}$. Exponentiating yields $Q_{\mathrm{BV}}\mathrm{e}^{\hbar\partial_{P}} = \mathrm{e}^{\hbar\partial_{P}}(Q_{\mathrm{BV}} + \hbar C)$.

Apply this identity to $\mathrm{e}^{-S^B_{\mathrm{int},\varepsilon}/\hbar}$ and expand by (3.11).

$$
\big(Q_{\mathrm{BV}} - \hbar\Delta_\tau\big)\mathrm{e}^{-F/\hbar} = -\frac{1}{\hbar}\Big(Q_{\mathrm{BV}} F + \frac{1}{2}\{F, F\}_\tau - \hbar\Delta_\tau F\Big)\mathrm{e}^{-F/\hbar}, \tag{3.11}
$$

On each internal line $Q_{\mathrm{BV}}$ produces the boundary kernel (Figure 3.1),

$$
P(\varepsilon,L) \;\longmapsto\; K_\varepsilon - K_L . \tag{3.13}
$$

Cutting $-K_L$ opens a loop or bridge. Both cancel against $\frac{1}{2}\{S_{\mathrm{int},\varepsilon}[L], S_{\mathrm{int},\varepsilon}[L]\}_L - \hbar\Delta_L S_{\mathrm{int},\varepsilon}[L]$. The defect has range $\sqrt{\varepsilon}$ and becomes local at $\varepsilon \to 0^+$.

> **Figure 3.1**

![**Figure 3.1.** In (3.12), $Q_{\mathrm{BV}}$ inserts $K_\varepsilon - K_L$. At $-K_L$ the bracket or Laplacian cancels the boundary, leaving UV lines $P(\varepsilon,L)$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-fig-primer-wick-cuts.png)

At fixed $L$, $\mathcal{D}_{\varepsilon,L}(0) = L - \varepsilon$. Counterterms independent of $L$ cancel the right side of (3.12), so $S_{\mathrm{int}}[L] := \lim_{\varepsilon\to 0^+}S_{\mathrm{int},\varepsilon}[L]$ obeys

$$
Q_{\mathrm{BV}} S_{\mathrm{int}}[L] + \tfrac{1}{2}\{S_{\mathrm{int}}[L], S_{\mathrm{int}}[L]\}_L - \hbar\Delta_L S_{\mathrm{int}}[L] = 0\qquad\text{for every } L > 0. \tag{3.14}
$$

## 3.3 Counterterms and renormalized composite operators

> **Input 3.3** (Local counterterms and obstructions [6, Chs.⁠ 2, 5], [7, §7.2, §8.2]).

(1) Over a pro-nilpotent base such as $\mathbb{C}[J]/(J^2)$, each local $\mathcal{V}$ has unique purely singular $\mathcal{V}^{\mathrm{CT}}(\varepsilon)$ giving $\lim_{\varepsilon\to 0^+}\mathcal{W}(P(\varepsilon,L), \mathcal{V} - \mathcal{V}^{\mathrm{CT}}(\varepsilon))$ for $L > 0$. Finite shifts are free.

(2) For a solution modulo $\hbar^{n+1}$, its order-$\hbar^{n+1}$ defect tends as $L \to 0^+$ to a local ghost-number-one $s = Q_{\mathrm{BV}} + \{S_{\mathrm{int,cl}}, -\}$-cocycle $O_{n+1}$. It lifts through order $\hbar^{n+1}$ precisely when $[O_{n+1}] = 0 \in H^1(\mathscr{O}_{\mathrm{loc}}(\mathscr{E}), s)$. Then $H^0(\mathscr{O}_{\mathrm{loc}}(\mathscr{E}), s)$ classifies lifts up to homotopy.

A homotopy $S_{\mathrm{int}}(t)[L] + \mathrm{d} t\,\Psi(t)[L]$ solves the master equation with differential $Q_{\mathrm{BV}} + \mathrm{d}_t$. Its $\mathrm{d} t$-component is $\partial_tS_{\mathrm{int}}(t)[L] = Q_{\mathrm{BV}}\Psi(t)[L] + \{S_{\mathrm{int}}(t)[L], \Psi(t)[L]\}_L - \hbar\Delta_L\Psi(t)[L]$.

A gauge path gives such a homotopy.

> Fix the finite counterterms by (3.14).

$$
Q_{\mathrm{BV}} S_{\mathrm{int}}[L] + \tfrac{1}{2}\{S_{\mathrm{int}}[L], S_{\mathrm{int}}[L]\}_L - \hbar\Delta_L S_{\mathrm{int}}[L] = 0\qquad\text{for every } L > 0. \tag{3.14}
$$

For a square-zero source $J$, $J^2 = 0$, the singular counterterms of $S_{\mathrm{int}} + J\mathcal{O}$ are $-S^{\mathrm{CT}}_{\mathrm{int}}(\varepsilon) - J\mathcal{O}^{\mathrm{CT}}(\varepsilon)$.

The coefficient of the source is Bogoliubov’s renormalized insertion.

> **Definition 3.4** (Renormalized composite operator and the differential at scale $L$).

Set $\mathcal{O}^B_\varepsilon := \mathcal{O} + \mathcal{O}^{\mathrm{CT}}(\varepsilon)$. The coefficient $\mathcal{O}_\varepsilon[L]$ in $\mathrm{e}^{-(S_{\mathrm{int},\varepsilon}[L] + J\mathcal{O}_\varepsilon[L])/\hbar} = \mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}}\mathrm{e}^{-(S^B_{\mathrm{int},\varepsilon} + J\mathcal{O}^B_\varepsilon)/\hbar}$ is

$$
\mathcal{O}_\varepsilon[L] = \mathrm{e}^{S_{\mathrm{int},\varepsilon}[L]/\hbar}\,\mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}}\big(\mathcal{O}^B_\varepsilon\,\mathrm{e}^{-S^B_{\mathrm{int},\varepsilon}/\hbar}\big),\qquad
\mathcal{O}_R[L] := \lim_{\varepsilon\to 0^+}\mathcal{O}_\varepsilon[L],\qquad
\hat{s}_L := Q_{\mathrm{BV}} + \{S_{\mathrm{int}}[L], -\}_L - \hbar\Delta_L . \tag{3.15}
$$

In $\mathcal{O}_\varepsilon[L]$ one marked $\mathcal{O}^B_\varepsilon$ contracts with vertices $-S^B_{\mathrm{int},\varepsilon}/\hbar$ through $P(\varepsilon,L)$.

> By (3.11), $\hat{s}_LY = \mathrm{e}^{S_{\mathrm{int}}[L]/\hbar}(Q_{\mathrm{BV}} - \hbar\Delta_L)(\mathrm{e}^{-S_{\mathrm{int}}[L]/\hbar}Y)$ implies $\hat{s}_L^2 = 0$. The flow $\mathcal{U}_{L\to L'}(Y) = \mathrm{e}^{S_{\mathrm{int}}[L']/\hbar}\mathrm{e}^{\hbar\partial_{P(L,L')}}(Y\mathrm{e}^{-S_{\mathrm{int}}[L]/\hbar})$ carries $\mathcal{O}_R[L]$ to $\mathcal{O}_R[L']$, intertwining $\hat{s}_L$ and $\hat{s}_{L'}$ (Proposition 3.2).

$$
\big(Q_{\mathrm{BV}} - \hbar\Delta_\tau\big)\mathrm{e}^{-F/\hbar} = -\frac{1}{\hbar}\Big(Q_{\mathrm{BV}} F + \frac{1}{2}\{F, F\}_\tau - \hbar\Delta_\tau F\Big)\mathrm{e}^{-F/\hbar}, \tag{3.11}
$$

For $s\mathcal{O} \neq 0$ add a variation source $J'$:

$$
\mathrm{d} J' = (-1)^{|\mathcal{O}|+1}J,\qquad
S_{\mathrm{int}}[L; J, J'] := S_{\mathrm{int}}[L] + J\,\mathcal{O}_R[L] + J'\,\hat{s}_L\mathcal{O}_R[L], \tag{3.16}
$$

Nilpotence $\hat{s}_L^2 = 0$ restores the master equation over $\mathbb{C}[J,J']/(J^2, JJ', J'^2)$.

The second source identifies $\hat{s}_L\mathcal{O}_R[L]$ as a renormalized insertion (§2).

> **Proposition 3.5** (Source-linear anomalous Master Ward identity).

In a fixed prescription there is a unique local differential $\hat{s} = s + \sum_{\substack{n \ge 1\\\mathrm{loop\ orders}}}\hbar^n s_n$ on $\mathscr{O}_{\mathrm{loc}}(\mathscr{E})[[\hbar]]$ with

$$
\hat{s}_L\big(\mathcal{O}_R[L]\big) = \big(\hat{s}\,\mathcal{O}\big)_R[L]\quad\text{for all }L > 0,\qquad
\hat{s}^2 = 0 . \tag{3.17}
$$

> *Proof.*

The bounded kernel $Q^{\mathrm{GF}}(k)(1 - \mathrm{e}^{-Lk^2})/k^2$ of $P(0,L)$ vanishes at $L \to 0^+$, suppressing internal trees. Thus $X_R[L]$ tends to $X$. Tree flow $Z[L'] = \mathcal{U}^{(0)}_{L\to L'}Z[L]$ and $Z[L] \to 0$ imply $Z[L]$ vanishes.

If $X_R[L] = 0$ for every $L$, its first coefficient $\hbar^mX_m$ obeys $X_m = 0$. This proves uniqueness.

At $\hbar^0$, $\hat{s}_L\mathcal{O}_R[L]$ and $(s\mathcal{O})_R[L]$ have common flow $\mathcal{U}_{L\to L'}$ and limit $s\mathcal{O}$.

Assuming agreement through $\hbar^{n-1}$, (3.16) identifies $D_n[L]$ with the $J$-component of the order-$\hbar^n$ two-source obstruction. Its $L \to 0^+$ limit is local by Input 3.3(2). Set it to $s_n\mathcal{O}$ and propagate by tree flow.

$$
\mathrm{d} J' = (-1)^{|\mathcal{O}|+1}J,\qquad
S_{\mathrm{int}}[L; J, J'] := S_{\mathrm{int}}[L] + J\,\mathcal{O}_R[L] + J'\,\hat{s}_L\mathcal{O}_R[L], \tag{3.16}
$$

Uniqueness applied to $(\hat{s}^2\mathcal{O})_R[L] = \hat{s}_L^2\mathcal{O}_R[L] = 0$ gives $\hat{s}^2 = 0$.

Proposition 3.5 realizes Definition 2.1 via the sourced identity (3.17) for $\mathcal{O}_R[L]$.

A finite operator change $\operatorname{id} + \mathcal{O}(\hbar)$ conjugates $\hat{s}$ and preserves all pages (§7).

## 3.4 Step-by-step computation of $s_n\mathcal{O}$

At fixed $L$ the source identity gives the cuts contributing to $s_n\mathcal{O}$ (Figure 3.2).

Use $s_0 = Q_{\mathrm{BV}} + \{S_{\mathrm{int}}, -\}_0$ with bracket $\{-,-\}_0$ from (2.1). Each monomial of $\mathcal{O}$ excludes conjugate field–antifield pairs, giving $\Delta_\tau\mathcal{O} = 0$.

Include quadratic supersymmetry–antifield terms in $Q_{\mathrm{BV}}$ (§4).

![**Figure 3.2.** In (3.18)–(3.28) the boundary gives $K_\varepsilon - K_L$. Its infrared part cancels against the scale-$L$ brackets. Removing $K_0(k) = 1$ leaves $\check{K}_\varepsilon(k) = \mathrm{e}^{-\varepsilon k^2} - 1$. Panels (c)–(e) give routing $(k_1, k_2, k_3) = (q, q-p_1, q-p_1-p_2)$, lower-variation subtraction and physical projection.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-fig-q1-workflow.png)

### 3.4.1 Step 1: the operator at scale $L$ and the identity with one source

Renormalize $A$, including $\mathcal{O}$ and $s_m\mathcal{O}$, with singular and finite counterterms $A_k^{\mathrm{CT}}(\varepsilon)$ (Definition 3.4).

$$
A^B_\varepsilon = A + \sum_{\substack{k\ge 1\\\mathrm{loop\ orders}}}\hbar^kA_k^{\mathrm{CT}}(\varepsilon),\qquad
A_\varepsilon[L] = \mathrm{e}^{S_{\mathrm{int},\varepsilon}[L]/\hbar}\,\mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}}\big(A^B_\varepsilon\,\mathrm{e}^{-S^B_{\mathrm{int},\varepsilon}/\hbar}\big) . \tag{3.18}
$$

For graph sum $X$, $[X]_{\hbar^n,\mathrm{irr}}$ extracts order $\hbar^n$ after removing external classical trees. At $\hbar^0$, $[A_R[L]]_{\hbar^0,\mathrm{irr}} = A$.

For $E_\tau(S) := Q_{\mathrm{BV}} S + \frac{1}{2}\{S, S\}_\tau - \hbar\Delta_\tau S$ and $\hat{s}_{L,\varepsilon} := Q_{\mathrm{BV}} + \{S_{\mathrm{int},\varepsilon}[L], -\}_L - \hbar\Delta_L$ the second-order identity $(Q_{\mathrm{BV}} - \hbar\Delta_\tau)(F\mathrm{e}^{-S/\hbar}) = (Q_{\mathrm{BV}} F + \{S, F\}_\tau - \hbar\Delta_\tau F - \frac{1}{\hbar}E_\tau(S)F)\mathrm{e}^{-S/\hbar}$ isolates the source-linear variation in (3.12).

> **Lemma 3.6** (Intertwining identity with one composite source).

For $0

$$
\hat{s}_{L,\varepsilon}\mathcal{O}_\varepsilon[L]
= \mathrm{e}^{S_{\mathrm{int},\varepsilon}[L]/\hbar}\,\mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}}\Big[\Big(Q_{\mathrm{BV}}\mathcal{O}^B + \{S^B, \mathcal{O}^B\}_\varepsilon - \hbar\Delta_\varepsilon\mathcal{O}^B - \tfrac{1}{\hbar}E_\varepsilon(S^B)\,\mathcal{O}^B\Big)\mathrm{e}^{-S^B/\hbar}\Big]_{\mathcal{O}\text{-conn}}, \tag{3.19}
$$

and $\hat{s}_{L,\varepsilon}\mathcal{O}_\varepsilon[L] \to (\hat{s}\mathcal{O})_R[L]$ as $\varepsilon \to 0^+$.

> *Proof.*

Extract the source-linear part of (3.12). Disconnected insertions of $E_\varepsilon(S^B)$ and $\mathcal{O}^B$ cancel against $\frac{1}{\hbar}E_L(S_{\mathrm{int},\varepsilon}[L])\mathcal{O}_\varepsilon[L]$ by the $J^0$ identity.

$$
\begin{aligned}
&\big(Q_{\mathrm{BV}} - \hbar\Delta_L\big)\,\mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}} = \mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}}\,\big(Q_{\mathrm{BV}} - \hbar\Delta_\varepsilon\big),\\[2pt]
&\Big(Q_{\mathrm{BV}} S_{\mathrm{int},\varepsilon}[L] + \tfrac{1}{2}\big\{S_{\mathrm{int},\varepsilon}[L], S_{\mathrm{int},\varepsilon}[L]\big\}_L - \hbar\Delta_L S_{\mathrm{int},\varepsilon}[L]\Big)\mathrm{e}^{-S_{\mathrm{int},\varepsilon}[L]/\hbar}\\
&\qquad = \mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}}\!\left[\Big(Q_{\mathrm{BV}} S^B_{\mathrm{int},\varepsilon} + \tfrac{1}{2}\big\{S^B_{\mathrm{int},\varepsilon}, S^B_{\mathrm{int},\varepsilon}\big\}_\varepsilon - \hbar\Delta_\varepsilon S^B_{\mathrm{int},\varepsilon}\Big)\mathrm{e}^{-S^B_{\mathrm{int},\varepsilon}/\hbar}\right].
\end{aligned} \tag{3.12}
$$

### 3.4.2 Step 2: the scale-$L$ cuts cancel and the ultraviolet cut loses its contact part

> By (3.13), the scale-$L$ cuts in (3.19) cancel against $\{S_{\mathrm{int},\varepsilon}[L], \mathcal{O}_\varepsilon[L]\}_L - \hbar\Delta_L\mathcal{O}_\varepsilon[L]$, leaving $\{-,-\}_\varepsilon$ (Figure 3.2(a)).

$$
P(\varepsilon,L) \;\longmapsto\; K_\varepsilon - K_L . \tag{3.13}
$$

$$
\hat{s}_{L,\varepsilon}\mathcal{O}_\varepsilon[L]
= \mathrm{e}^{S_{\mathrm{int},\varepsilon}[L]/\hbar}\,\mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}}\Big[\Big(Q_{\mathrm{BV}}\mathcal{O}^B + \{S^B, \mathcal{O}^B\}_\varepsilon - \hbar\Delta_\varepsilon\mathcal{O}^B - \tfrac{1}{\hbar}E_\varepsilon(S^B)\,\mathcal{O}^B\Big)\mathrm{e}^{-S^B/\hbar}\Big]_{\mathcal{O}\text{-conn}}, \tag{3.19}
$$

At separation $\sqrt{\varepsilon}$ split off the contact $K_0(k) = 1$ (Figure 3.2(b)):

$$
\{A, B\}_\varepsilon = \{A, B\}_0 + \{A, B\}_{\check{K}_\varepsilon},\qquad
\check{K}_\varepsilon(k)\,\delta^\Lambda{}_\Sigma = \big(K_\varepsilon(k) - K_0(k)\big)\delta^\Lambda{}_\Sigma = \big(\mathrm{e}^{-\varepsilon k^2} - 1\big)\delta^\Lambda{}_\Sigma . \tag{3.20}
$$

Applying the differential to the weight gives the bulk vertex in (3.19).

$$
\begin{aligned}(Q_{\mathrm{BV}}-\hbar\Delta_\varepsilon)\,\mathrm e^{-S^B/\hbar}&=-\hbar^{-1}E_\varepsilon(S^B)\,\mathrm e^{-S^B/\hbar},\\
\{S^B,\mathcal O^B\}_\varepsilon&=\{S^B,\mathcal O^B\}_{K_0}+\{S^B,\mathcal O^B\}_{K_\varepsilon-K_0},\\
K_\varepsilon(k)&=\mathrm e^{-\varepsilon k^2},\qquad K_0(k)=1.\end{aligned}
$$

> Use $s_0\mathcal{O} = Q_{\mathrm{BV}}\mathcal{O} + \{S_{\mathrm{int}}, \mathcal{O}\}_0$ and $Q_{\mathrm{BV}} S_{\mathrm{int}} + \frac{1}{2}\{S_{\mathrm{int}}, S_{\mathrm{int}}\}_0 = 0$ in (3.19):

$$
\hat{s}_{L,\varepsilon}\mathcal{O}_\varepsilon[L]
= \mathrm{e}^{S_{\mathrm{int},\varepsilon}[L]/\hbar}\,\mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}}\Big[\Big(Q_{\mathrm{BV}}\mathcal{O}^B + \{S^B, \mathcal{O}^B\}_\varepsilon - \hbar\Delta_\varepsilon\mathcal{O}^B - \tfrac{1}{\hbar}E_\varepsilon(S^B)\,\mathcal{O}^B\Big)\mathrm{e}^{-S^B/\hbar}\Big]_{\mathcal{O}\text{-conn}}, \tag{3.19}
$$

$$
\begin{aligned}
Q_{\mathrm{BV}}\mathcal{O}^B + \{S^B, \mathcal{O}^B\}_\varepsilon - \hbar\Delta_\varepsilon\mathcal{O}^B
&= s_0\mathcal{O} + s_0(\mathcal{O}^B - \mathcal{O}) + \{S^B - S_{\mathrm{int}},\, \mathcal{O}^B\}_0 + \{S^B, \mathcal{O}^B\}_{\check{K}_\varepsilon} - \hbar\Delta_\varepsilon(\mathcal{O}^B - \mathcal{O}),\\
E_\varepsilon(S^B)
&= s_0(S^B - S_{\mathrm{int}}) + \tfrac{1}{2}\{S^B - S_{\mathrm{int}},\, S^B - S_{\mathrm{int}}\}_0 + \tfrac{1}{2}\{S^B, S^B\}_{\check{K}_\varepsilon} - \hbar\Delta_\varepsilon S^B .
\end{aligned} \tag{3.21}
$$

The subtraction $-1 = -K_0(k)$ removes the classical contact.[3]

In $\Delta_\varepsilon S_{\mathrm{int}}$, $C^B{}_{BA} = \operatorname{tr}\operatorname{ad}(e_A) = 0$ kills the adjoint trace. Conjugate statistics cancel the matter traces $\operatorname{tr}_\mathcal{R}(t_A)K_\varepsilon(0)\mathfrak{c}^A$ for compact reductive $\mathfrak{g}$.

> [3] In the twist on $\mathbb{C}^2$ (§4, Paper III [27]), each loop cut carries $+K^{\mathrm{hol}}_\varepsilon$.

Bulk cuts use $Q_{\mathrm{BV}} S_{\mathrm{int}} = -\frac{1}{2}\{S_{\mathrm{int}}, S_{\mathrm{int}}\}_0$. Operator cuts use $Q_{\mathrm{BV}}\mathcal{O} - s_0\mathcal{O} = -\{S_{\mathrm{int}}, \mathcal{O}\}_0$.

In the twist $S_{\mathrm{hol,int}}$ has type $(0,2)$ and $\bar{\partial}S_{\mathrm{hol,int}} = 0$. Thus $\{S_{\mathrm{hol,int}}, S_{\mathrm{hol,int}}\}_0 = 0$ separately, removing the bulk $-K_0$ term.

For $(0,0)$-form inputs, the $-K_0$ contact gives an antisymmetric bubble numerator $\varepsilon^{\dot{a}\dot{b}}(q' + \alpha P)_{+\dot{a}}(q' + (\alpha - 1)P)_{+\dot{b}}$ with zero integral.

At fixed momentum $|\check{K}_\varepsilon(k)| \le \min(1, \varepsilon k^2)$.

On a bridge $p$ is fixed externally, so $\check{K}_\varepsilon(p) = -\varepsilon p^2 + \mathcal{O}(\varepsilon^2p^4) \to 0$.

On a loop $\mathrm{e}^{-\varepsilon k^2} - 1$ selects the ultraviolet region $k^2 \gtrsim 1/\varepsilon$.

### 3.4.3 Step 3: the one-loop formula, its finiteness and its counterterms

Subtracting $(s_0\mathcal{O})_\varepsilon[L]$ removes $s_0\mathcal{O}$ from (3.21) and leaves $-(s_0\mathcal{O})_1^{\mathrm{CT}}(\varepsilon)$ at order $\hbar$.

> Operator cut $\{S_{\mathrm{int}}, \mathcal{O}\}_{\check{K}_\varepsilon}$ and bulk cut $-\frac{1}{\hbar}\frac{1}{2}\{S_{\mathrm{int}}, S_{\mathrm{int}}\}_{\check{K}_\varepsilon}\mathcal{O}$ open loops through $\mathcal{O}$. Attached loops away from $\mathcal{O}$ vanish by (3.14).

$$
Q_{\mathrm{BV}} S_{\mathrm{int}}[L] + \tfrac{1}{2}\{S_{\mathrm{int}}[L], S_{\mathrm{int}}[L]\}_L - \hbar\Delta_L S_{\mathrm{int}}[L] = 0\qquad\text{for every } L > 0. \tag{3.14}
$$

Order-$\hbar$ counterterms enter at tree level. Taking $[\cdots]_{\hbar,\mathrm{irr}}$ gives (Figure 3.2(c))

$$
s_1\mathcal{O}
= \lim_{\varepsilon\to 0^+}\Bigg[\sum_{\substack{\Gamma\\\mathrm{one\text{-}loop\ graphs}}}\;\sum_{\substack{c\in\mathrm{loop}(\Gamma)\\\mathrm{cut\ lines}}}\mathcal{I}_{\Gamma,c}\big(\check{K}_\varepsilon;\,P(\varepsilon,L)\big)
+ s_0\big(\mathcal{O}_1^{\mathrm{CT}}(\varepsilon)\big) + \big\{S_{\mathrm{int},1}^{\mathrm{CT}}(\varepsilon),\, \mathcal{O}\big\}_0 - \big(s_0\mathcal{O}\big)_1^{\mathrm{CT}}(\varepsilon)\Bigg]. \tag{3.22}
$$

For bridgeless $\Gamma$, put $\check{K}_\varepsilon$ on cut edge $c$ and $P(\varepsilon,L)$ elsewhere. The sign of $\mathcal{I}_{\Gamma,c}$ comes from $+\{S_{\mathrm{int}}, \mathcal{O}\}_{\check{K}_\varepsilon}$ at the insertion and $-\frac{1}{2}\{S_{\mathrm{int}}, S_{\mathrm{int}}\}_{\check{K}_\varepsilon}$ in the bulk.

Hold $L$ finite. The limit is independent of $L$.

![**Figure 3.3.** Both poles $1/\varepsilon$, $\log\varepsilon$ cancel in (3.23) between (a) the hard cut, (b) $s_0$ on $\mathcal{O}_{1,\mathrm{div}}^{\mathrm{CT}}$, (c) $S_{\mathrm{int},1,\mathrm{div}}^{\mathrm{CT}}$ and (d) $(s_0\mathcal{O})_{1,\mathrm{div}}^{\mathrm{CT}}$.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/p2-fig-ct-trio-locking.png)

> **Lemma 3.7** (One-loop composite counterterm trio: $\mathcal{O}_1^{\mathrm{CT}}$, $s_0(\mathcal{O}_1^{\mathrm{CT}})$, and $(s_0\mathcal{O})_1^{\mathrm{CT}}$).

Write the singular and finite parts as $\mathcal{O}_1^{\mathrm{CT}}(\varepsilon) = \mathcal{O}_{1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon) + \mathcal{O}_1$, $S_{\mathrm{int},1}^{\mathrm{CT}}(\varepsilon) = S_{\mathrm{int},1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon) + \delta S_1$ and $(s_0\mathcal{O})_1^{\mathrm{CT}}(\varepsilon) = (s_0\mathcal{O})_{1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon) + (s_0\mathcal{O})_1$.

(1) The singular counterterms cancel the divergent cuts:

$$
(s_0\mathcal{O})_{1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon) - s_0\big(\mathcal{O}_{1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon)\big) - \big\{S_{\mathrm{int},1,\mathrm{div}}^{\mathrm{CT}}(\varepsilon),\, \mathcal{O}\big\}_0
  = \operatorname{div}_{\varepsilon\to 0^+}\sum_{\substack{\Gamma,c\\\mathrm{cut\ graphs}}}\mathcal{I}_{\Gamma,c}\big(\check{K}_\varepsilon;\,P(\varepsilon,L)\big). \tag{3.23}
$$

(2) The finite part is $s_1\mathcal{O} = \operatorname{fin}_{\varepsilon\to 0^+}\sum_{\substack{\Gamma,c\\\mathrm{cut\ graphs}}}\mathcal{I}_{\Gamma,c} + s_0\mathcal{O}_1 + \{\delta S_1, \mathcal{O}\}_0 - (s_0\mathcal{O})_1$.

(3) For two-letter $\mathcal{O}$ use $s_0 = Q_{\mathrm{BV}} + s^{(1)} + \cdots$, with linear part $s^{(1)}$. In $\mathcal{O}_{1,\mathrm{div}}^{\mathrm{CT}} = (A_{\mathcal{O}} + A_1)\log(\varepsilon\mu^2)$, $A_{\mathcal{O}}$ and $A_1$ denote two- and one-letter logs. Put $S_{\mathrm{int},1,\mathrm{div}}^{\mathrm{CT}} = -A_S\log(\varepsilon\mu^2)$ and $(s_0\mathcal{O})_{1,\mathrm{div}}^{\mathrm{CT}} = A_P\log(\varepsilon\mu^2)$.

By Lemma 3.8 the two-letter cuts have zero logarithm, hence

$$
Q_{\mathrm{BV}} A_{\mathcal{O}} + s^{(1)}(A_1) - \{A_S, \mathcal{O}\}_0 = A_P . \tag{3.24}
$$

> *Proof.*

At fixed $L > 0$, $\mathcal{O}_R[L]$, $S_{\mathrm{int}}[L]$ and $(s_0\mathcal{O})_R[L]$ are finite. Decay of $K_L$ gives a finite $\hat{s}_{L,\varepsilon}\mathcal{O}_\varepsilon[L] - (s_0\mathcal{O})_\varepsilon[L]$.

At order $\hbar$, (3.22) separates into cuts, singular counterterms at $1/\varepsilon$ and $\log\varepsilon$, and finite terms.

Equating poles and $\varepsilon^0$ gives (1) and (2).

In Figure 3.3 the hard loop on $s_0\mathcal{O}$ splits into the $s_0$ variation of the hard operator loop, the action insertion and the cut shell.

On two letters $s_0$ acts on $A_1$ through $s^{(1)}$ and on $A_{\mathcal{O}}$ through $Q_{\mathrm{BV}}$. The $\log(\varepsilon\mu^2)$ coefficient of (3.23) is $A_P - Q_{\mathrm{BV}} A_{\mathcal{O}} - s^{(1)}(A_1) + \{A_S, \mathcal{O}\}_0$ and vanishes.

> **Lemma 3.8** (A cut graph carries no logarithm of the cutoff).

For $\varepsilon$-independent gauge fixing and $P(\varepsilon,L) = Q^{\mathrm{GF}}\int_\varepsilon^L K_\tau\,\mathrm{d}\tau$, take an $E$-line one-loop graph $\mathcal{I}_{\Gamma,c}$ of (3.22) on arbitrary holomorphic jets of $\mathcal{O}$.

At fixed $L > 0$,

$$
\mathcal{I}_{\Gamma,c}\big(\check{K}_\varepsilon; P(\varepsilon,L)\big) = \sum_{\substack{k\in\{1,\dots,k_{\max}\}\\\mathrm{power\ poles}}}\varepsilon^{-k}\,C_k(\Gamma, c) + C_0(\Gamma, c) + \mathcal{O}(\varepsilon\log\varepsilon), \tag{3.25}
$$

Each $C_k$ is polynomial in external momenta. Each monomial in $C_0$ has coefficient in $\mathbb Q+\mathbb Q\log\!\big(E/(E-1)\big)$.

> *Proof.*

The Gaussian term with $n$ Wick pairs and $j$ exponent powers has proper-time degree $j - n - 2$.

Rescale $\tau_m = \varepsilon$ and $\tau_e = \varepsilon u_e$:

$$
\varepsilon^{-k}\int_{[1,L/\varepsilon]^{E-1}}\big[f(1,u) - f(0,u)\big]\,\mathrm{d}^{E-1}u,\qquad k = n + 3 - E - j,
$$

with $f$ homogeneous of degree $-k-(E-1)$.

For $k \ge 1$ the integral converges. At $k = 0$ cancellation leaves $\log\frac{E}{E-1}$ and rationals. At $k

### 3.4.4 Step 4: the recursion to every loop order

> Insert each known $s_0\mathcal{O}, \dots, s_{n-1}\mathcal{O}$ at $L$ by (3.18), through $\hbar^{n-m}$, and subtract under the same Wick operator:

$$
A^B_\varepsilon = A + \sum_{\substack{k\ge 1\\\mathrm{loop\ orders}}}\hbar^kA_k^{\mathrm{CT}}(\varepsilon),\qquad
A_\varepsilon[L] = \mathrm{e}^{S_{\mathrm{int},\varepsilon}[L]/\hbar}\,\mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}}\big(A^B_\varepsilon\,\mathrm{e}^{-S^B_{\mathrm{int},\varepsilon}/\hbar}\big) . \tag{3.18}
$$

$$
\begin{aligned}
s_n\mathcal{O} = \lim_{\varepsilon\to 0^+}\Bigg[\mathrm{e}^{S_{\mathrm{int},\varepsilon}[L]/\hbar}\,\mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}}\Big\{\Big(&Q_{\mathrm{BV}}\mathcal{O}^B + \{S^B, \mathcal{O}^B\}_\varepsilon - \hbar\Delta_\varepsilon\mathcal{O}^B - \tfrac{1}{\hbar}E_\varepsilon(S^B)\,\mathcal{O}^B\\
&- \sum_{\substack{m\in\{0,\dots,n-1\}\\\mathrm{lower\ loops}}}\hbar^m(s_m\mathcal{O})_\varepsilon^B\Big)\mathrm{e}^{-S^B/\hbar}\Big\}_{\mathrm{conn}}\Bigg]_{\hbar^n,\,\mathrm{irr}} .
\end{aligned} \tag{3.26}
$$

Bulk subdivergences insert $S_{\mathrm{int},k}^{\mathrm{CT}}$. Subdivergences at $x$ insert $\mathcal O_k^{\mathrm{CT}}(x)$.

Expand each bare $s_m\mathcal O$ through order $n-m$ in (3.26).

$$
\begin{aligned}(s_m\mathcal O)^B_\varepsilon & = s_m\mathcal O + \sum_{\substack{k\geq1\\\mathrm{counterterm\ orders}}}\hbar^k(s_m\mathcal O)^{\mathrm{CT}}_k(\varepsilon),\\
\Big[\hbar^m(s_m\mathcal O)_\varepsilon[L]\Big]_{\hbar^n}&=\Big[(s_m\mathcal O)_\varepsilon[L]\Big]_{\hbar^{n-m}},\\
\Big[-(s_0\mathcal O)_\varepsilon[L]-\hbar(s_1\mathcal O)_\varepsilon[L]\Big]_{\hbar^2}&=-\Big[(s_0\mathcal O)_\varepsilon[L]\Big]_{\hbar^2}-\Big[(s_1\mathcal O)_\varepsilon[L]\Big]_{\hbar}.\end{aligned}
$$

By Theorem 8.2, $s_n\mathcal{O}$ is local and independent of $L$.

At two loops, for $s_0\mathcal{O} = 0$ (Figure 3.2(d)),

$$
\begin{aligned}
s_2\mathcal{O} = \lim_{\varepsilon\to 0^+}\Bigg[
&\sum_{\substack{\Gamma,c\\\mathrm{two\text{-}loop,\ one\ cut}}}\!\mathcal{I}_{\Gamma,c}\big(\check{K}_\varepsilon;\,P(\varepsilon,L)\big)
+ \sum_{\substack{\Gamma,c\\\mathrm{one\text{-}loop,\ CT\ vertex}}}\!\mathcal{I}_{\Gamma,c}\big(\check{K}_\varepsilon;\,P(\varepsilon,L);\,\mathcal{O}_1^{\mathrm{CT}}(\varepsilon), S_{\mathrm{int},1}^{\mathrm{CT}}(\varepsilon)\big)\\
&- \sum_{\substack{\Gamma'\\\mathrm{one\text{-}loop\ graphs}}}\!\mathcal{I}_{\Gamma'}\Big(s_1\mathcal{O} - s_0\big(\mathcal{O}_1^{\mathrm{CT}}(\varepsilon)\big) - \big\{S_{\mathrm{int},1}^{\mathrm{CT}}(\varepsilon),\,\mathcal{O}\big\}_0;\,P(\varepsilon,L)\Big) - \big(s_1\mathcal{O}\big)_1^{\mathrm{CT}}(\varepsilon)\\
&+ s_0\big(\mathcal{O}_2^{\mathrm{CT}}(\varepsilon)\big) + \big\{S_{\mathrm{int},2}^{\mathrm{CT}}(\varepsilon),\,\mathcal{O}\big\}_0 + \big\{S_{\mathrm{int},1}^{\mathrm{CT}}(\varepsilon),\,\mathcal{O}_1^{\mathrm{CT}}(\varepsilon)\big\}_0 - \Delta_\varepsilon\mathcal{O}_1^{\mathrm{CT}}(\varepsilon)
\Bigg].
\end{aligned} \tag{3.27}
$$

Counterterm graphs of $s_1\mathcal{O}$ occur in both (3.21) and the flow of $s_1\mathcal{O}$ and cancel.

One-loop counterterms subtract subdivergences. Subtract $s_1\mathcal{O}$ and $(s_1\mathcal{O})_1^{\mathrm{CT}}$ to remove the $L$-dependent collision tail (Theorem 8.4).

### 3.4.5 Step 5: from $s_n\mathcal{O}$ to the physical supercharge $Q_n\mathcal{O}$

The BV outputs $s_n\mathcal{O}$ include ghosts and antifields.

Shift the representative by $\widetilde{\mathcal{O}} = \mathcal{O} + \sum_{\substack{k\ge 1\\\mathrm{shifts}}}\hbar^k\mathcal{O}_k$:

$$
\big(\hat{s}\widetilde{\mathcal{O}}\big)_{\hbar^n} = s_n\mathcal{O} + \sum_{\substack{k\in\{1,\dots,n\}\\\mathrm{scheme\ shifts}}} s_{n-k}\mathcal{O}_k,
\qquad
Q_n\mathcal{O} = \big(\hat{s}\widetilde{\mathcal{O}}\big)_{\hbar^n}\Big|_{\mathfrak{c} = \varphi^\ddagger = 0}\quad\text{modulo equations of motion}, \tag{3.28}
$$

so the higher-loop variations $s_{n-k}$ act on the finite shifts $\mathcal{O}_k$.

In $\mathcal{N}=1$, the relation (4.8) trades $(\nabla_{+\dot{a}}\mathfrak{c})^A$ for $-2\bar{\lambda}_{\dot{a}}{}^A$ (Figure 3.2(e)).

Keep external antifields in $s_n\mathcal{O}$ until physical projection.
