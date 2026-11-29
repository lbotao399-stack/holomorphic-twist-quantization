# Stage 30: scale dependence and the non-renormalization of W-bar

**Question (2026-11-29).** Close the remaining gap of Stage 29: for a general $\bar W$ beyond one loop, is the matched coupling $\bar W(\hbar)$ equal to $\bar W$?

**Answer** ([`report/rg_nonrenormalization.tex`](report/rg_nonrenormalization.tex)). This is a drop-in, §9.3.3, placed right after the Stage-29 subsection. The patched article, which contains Stages 28–30, is [`report/article_with_stage30.pdf`](report/article_with_stage30.pdf), pp. 72–74. The argument map is [`report/argument_map.pdf`](report/argument_map.pdf).

- **The literal question has no scheme-free answer.** A finite counterterm $\int d^2\bar\theta\,P(\bar\Phi)$ is closed and allowed by the QME, and it moves $\bar W(\hbar)$ arbitrarily. Its scheme-independent content is the running, and that is settled.
- **Lemma 9.10.** Let the twisted dilation $D_\lambda$ act by $x\mapsto\lambda x$ and rescale fields by $\lambda^{\rm wt}$, with ${\rm wt}=\Delta+\frac12R+{\rm tdeg}$. Since ${\rm wt}(\xi^-)=0$, $D_\lambda$ fixes $\xi_0$. Then:
  - $\rho_\lambda S[L]=D_\lambda^*S[\lambda^2L]$ maps quantizations to quantizations;
  - $\mathcal T_{\rm twist}\rho_\lambda\simeq\rho_\lambda\mathcal T_{\rm twist}$, by the weights of the transfer data in Lemma 8.4;
  - the counterterm-free holomorphic quantization is $\rho_\lambda$-invariant: it has no counterterms, hence no scale.
- **Thm 9.11.** $\bar W_{\rho_\lambda S}(\hbar)\in e^{\hbar\mathfrak f}\cdot\bar W_S(\hbar)$, i.e. $\rho_\lambda S$ is homotopic to a flavour rotation of $S$. Consequences:
  1. At every loop, the scale-dependent counterterms of $\bar W$, of the BV-transformation part, of $g$ and of $W$ are field/antifield redefinitions plus a flavour rotation of $\bar\phi$. This is the original question, answered for all scale-dependent counterterms.
  2. The pages are scale independent.
  3. In the matched scheme, $\beta_{\bar W}=\gamma\cdot\bar W$ to all orders for every $(\mathfrak g,\mathcal R,\bar W)$.
  4. A finite $\bar W(\hbar)-\bar W$ does not run; it is a coordinate choice, removed by Thm 9.9(3).
- **Consistency.** In the untwisted complex the dilatation anomaly $\propto\beta(g)\int F^2$ of §2 is non-exact. After twisting it is the gauge-coupling direction, which App. C shows to be exact.
- **Literature (Remark 9.12).** Grisaru–Siegel–Roček (loop corrections are D-terms), Seiberg (holomorphy), Martin–Vaughn (two-loop DRED $\beta_Y=Y\gamma$).

**Edits to earlier drop-ins.** Stage 28 Remark 8.13 and the closing paragraph of Stage 29 §9.3 now point to Thm 9.11.

**Scope.**
- Massless marginal sector, $F$-equivariant quantizations in gauge $Q^{\rm GF}_{\rm std}$; Costello's RG action (Ch. 4) is used as an input.
- Dilation covariance of $\mathcal T_{\rm twist}$ rests on the weight homogeneity of every ingredient, together with uniqueness of the Kan lifts up to homotopy.
