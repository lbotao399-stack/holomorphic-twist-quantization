# Stage 27: renormalized BV canonical transformations and the universal one-loop bracket

**Question (2026-11-29).** Stage 26 found the same one-loop supercharge kernel in two quantizations that share no regulator,
no gauge and no breaking mechanism:
- dimensional regularization (BMHV, two different $\gamma_5$ continuations) in Lorenz–Feynman gauge;
- the heat kernel in split gauge, followed by the twist transfer.

What does that mean for Costello's BV formalism, organized with pAQFT?

**Answer** ([`report/ren_canonical.tex`](report/ren_canonical.tex), drop-in at the end of the article's pAQFT section; argument map [`report/argument_map.pdf`](report/argument_map.pdf)):

1. **Renormalized BV canonical transformations** (Definition `ren-canonical`, Proposition `ren-canonical`). These are filtered maps $T = T_0+\hbar T_1+\cdots$ that intertwine the renormalized quantum BV differentials on local operators, where $T_0$ is an algebra automorphism. There are three sources:
   - changes of prescription with finite counterterms, $\widetilde{\mathcal S} = \mathcal S\circ Z$ with $Z(S)\neq S$ allowed. This gives $\widetilde s_1 = s_1 + \{z_1,-\} + [s,\zeta]$ with $sz_1 = 0$, generalizing the article's Prop. `amwi_op`(2);
   - classical canonical transformations;
   - Costello homotopies: the gauge path and the twist transfer of Thm. `obs`.
2. **Universality of the one-loop bracket** (Theorem `ren-bracket`). On $\mathrm{BPS}_1 = H(\mathcal F, s)$, any such map changes $d_1$ only by conjugation with $T_0$ and by a derivation $\{z_1,-\}$. So the Koszul bracket $\langle X,Y\rangle_1 = d_1(XY) - d_1(X)Y \mp X d_1(Y)$ is the same for every regularization, scheme, finite counterterm, coupling redefinition and gauge.
3. **The bracket is the two-site (fan) kernel** (Lemma `ren-two-site`). At orders $g^2$ and $g\bar W$, $d_1$ is second order on letter words.
4. **Check.** In dimensional regularization the spectator (derivation) graph terms cancel exactly in all 26 letter families. So with minimal subtraction $d_1 = \langle\,,\rangle_1 + \{\delta S_{\rm fin},-\}$ on letter pairs: the BMHV symmetry-restoring counterterms enter only through a derivation. For a clean reproduction use `python3 stage52/check.py`. It recomputes the spectator terms and checks `onesite_gen.json` without the Stage 26 intermediate files.

**Physical consequences** (in the drop-in):
- (i) Scheme dependence of the one-loop supercharge is a renormalization of letters and couplings; this is exactly the freedom $\bar W(\hbar)$, $\exp(\hbar\mathfrak f^F)$ of Thm. `comparison`.
- (ii) At matched couplings, one-loop lifting ($\mathrm{BPS}_2$) is given by the fan kernel in any scheme, DR/MS-bar included.
- (iii) The Konishi anomaly is the bracket $\langle\bar\phi_I,\hat\psi_+^I\rangle_1\propto T(\mathcal R)\,\bar\lambda\bar\lambda$. It is scheme independent, but its mechanism moves with the regularization: the heat-kernel triangle, $\Delta_{\rm SUSY}$, or $\Delta_{\rm BRST}$.
- (iv) The glueball relation is $\langle\hat{\mathfrak f},\hat{\mathfrak f}\rangle_1$.

**Scope.** The theorem concerns $s$-closed words. The open-index, network-by-network agreement of Stage 26 is stronger than the theorem requires. The main theorem of renormalization is used as an input for the BMHV prescription; it is proved in [DFKR] for scalar fields.

## The Konishi coefficient against the literature (2026-11-29)

[`report/konishi_norm.tex`](report/konishi_norm.tex) is a drop-in placed after the consequences (Proposition `konishi-norm`, Remark `konishi-bk`, a Background Card). It is checked by [`konishi_norm.py`](konishi_norm.py) → `konishi_norm.json`: the arithmetic is exact (sympy), and `--engine` adds the DR engine at $\theta=0$. Run `python3 stage27/konishi_norm.py --engine` from the root. Each coefficient comes from the Stage 52 vertex enumeration, with the pole checked before the finite part.

- **The article's coefficient.** At coincident points, eq. (`all-16-general`) gives $\frac{1}{32\pi^2}\cdot\frac12\cdot i\sqrt2 g^2\,{\rm tr}_{\mathcal R}(\partial c\,\partial c)$. With $\partial_{+\dot a}c\mapsto2\bar\lambda_{\dot a}$ this is $\frac{i\sqrt2 g^2}{16\pi^2}{\rm tr}_{\mathcal R}\bar\lambda\bar\lambda$, the value of Prop. `konishi` in both gauges. Since $s\hat\psi_+=-i\sqrt2\,\partial\bar W$ at tree level, $[\bar\phi_I\partial^I\bar W] = \frac{\hbar g^2}{16\pi^2}[{\rm tr}_{\mathcal R}\bar\lambda_{\dot a}\bar\lambda^{\dot a}]$.
- **The literature.** CDSW (hep-th/0211170) eqs. (1.5), (3.3), (3.4) give $\bar D^2J=\Phi\partial W-2T(\mathcal R)S$ with action $\int d^2\theta\,2\pi i\tau S$. Written through the action this is $[\bar\Phi\partial\bar W] = -\frac{g^2T}{4\pi^2}[\bar{\mathcal K}]$, which is independent of the Wick rotation, the sign of the action and $\theta$ rescalings. With the article's $\bar{\mathcal K}=-\frac14\kappa\bar{\mathcal W}\bar{\mathcal W}$ and $\bar{\mathcal W}|=\bar\lambda$, it becomes $\frac{g^2}{16\pi^2}{\rm tr}_{\mathcal R}\bar\lambda\bar\lambda$. This is **the same coefficient and the same sign** relative to $\bar\phi\partial\bar W$. The phase of $\bar{\mathcal W}$ is fixed by the $-\frac14\kappa DD$ term of the action.
- **Adler–Bell–Jackiw.** The same coefficient makes the Jacobian of $\Phi\to e^{i\alpha}\Phi$ equal to $\alpha\frac{g^2}{32\pi^2}{\rm tr}_{\mathcal R}(\varepsilon ff)$. That is the anomaly of one Weyl fermion, $\theta_{\rm YM}$ shifted by $2T(\mathcal R)\alpha$. Budzik–Kulp (arXiv:2512.07771) eq. (28), $g^2\frac{2C(R)}{16\pi^2}{\rm Tr}\bar W\bar W$, is the same number.
- **The holomorphic twist (Budzik–Kulp eqs. (96), (104), footnote 23).** Their $(b,c)$ and $(\beta,\gamma)$ brackets have equal coefficients $\frac12$. Matched through the tree differentials ($c_{\rm BK}=gc$; $\beta\gamma$ is $2\sqrt2g$ larger relative to $b$), they predict $|\langle\hat\psi_+,\bar\phi\rangle_1/\langle\hat{\mathfrak f},c\rangle_1|=\sqrt2/4$ for an adjoint multiplet. Eq. (`all-16-general`) has $i\sqrt2g^2$ against $4g^2$, which is the same ratio.
- **Engine.** At $\theta_1=\theta_2=0$ the DR value equals the heat kernel for every network of $(\bar\phi,\hat\psi_+)$, $(\hat\psi_+,\bar\phi)$, $(c,\hat{\mathfrak f})$ and $(\hat{\mathfrak f},c)$.

[`report/article_with_konishi_norm.pdf`](report/article_with_konishi_norm.pdf) is the current article (`article_current/`) with this drop-in at the end of §7 (pp. 56–57). The argument map now includes the Konishi branch.
