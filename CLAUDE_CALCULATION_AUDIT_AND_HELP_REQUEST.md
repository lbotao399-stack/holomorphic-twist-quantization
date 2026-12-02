# Honest Calculation Audit & Verification / Completion Request for Claude

**Date:** 2026-12-02  
**Target Manuscript:** `article_current/` (`sec3_dr_oneloop.tex` = Chapter 3; `sec4_diagrams.tex` = Chapter 6; `sec5_paqft_transfer.tex`–`sec8_conclusion.tex` = Chapters 7–10)  
**Companion Inline LaTeX Tags:** Every item below is also marked in situ inside `article_current/*.tex` with `% [CLAUDE-AUDIT: ChX-Y]` so you can grep `CLAUDE-AUDIT` directly across `article_current/`.

---

## Why This Document Exists

In `article_current/`, several key multi-diagram physical calculations in **Chapter 3** (one-loop BMHV dimensional regularization) and **Chapter 6** (four-dimensional standard-gauge vs.\ split-gauge Feynman-diagram contraction onto the holomorphic twist) were previously either:
1. Summarized structurally or deduced by cohomology/representation rigidity rather than computed diagram-by-diagram from the bare four-dimensional component action; or
2. Updated at the prose/formula level (most notably replacing the `stage26/chiral/` sterile-partner BMHV scheme by the **single-Majorana chiral-$\gamma_5$** BMHV scheme in Chapter 3, and upgrading Konishi in Chapter 6 to **open colour indices $(I, J)$ and general superpotentials $(W, \Wb) \neq 0$**) without yet having full standalone symbolic replay scripts for every standard-gauge / complex-representation sub-channel.

Below is an **unvarnished, equation-by-equation inventory** separating **(A) what is explicitly computed and verified by runnable scripts in `article_current/checks/`** from **(B) omitted, compressed, or subtle calculations where Claude's independent symbolic verification and full analytic completion are requested**.

---

## Part I — What Was Newly Computed & Script-Verified in `article_current/checks/` (Please Audit Independently!)

Run both scripts directly:
```bash
python3 article_current/checks/enumerate_konishi_open.py
python3 article_current/checks/verify_ch06_all_pairs.py
```

1. **Exhaustive graph census for colour-open Konishi $\mathcal{O}_{\mathrm{Kon},I}{}^J(x) := \bar{\phi}_I(x)(\psi_+{}^J(x) - \mathrm{i}\sqrt{2}\,\bar{F}^{\ddagger J}(x))$ at general $(\mathfrak{g}, \mathcal{R}, W, \overline{W})$ (`enumerate_konishi_open.py`):**
   - Enumerates all 38 cubic/quartic interaction vertices of `(5.2)–(5.5)` and all propagators across $(\sigma, t, t', t'') \in [0,1]^4$: proves **0 two-vertex cut bubbles**, **0 gluon/quartic cut triangles**, and **exact 15 cut-triangle contractions** (`4` Yukawa–BRST + `1` superpotential $W\overline{W}$ in $\Qstd$, plus `4` split BRST–BRST triangles along $t \in [0,1]$).
2. **Colour-open general-$(W, \overline{W})$ Konishi amplitudes & $\log\frac{3}{2}$ homotopy cancellation (`sec4_diagrams.tex` §6.1, `eq:konishi-O-ct`, `prop:konishi`, `verify_ch06_all_pairs.py`):**
   - Proves the exact $(1-t)^2$ Yukawa one-loop UV counterterm cancellation across all three counterterm objects $s_0(\mathcal{O}_{1,\mathrm{div}}^{\mathrm{CT}}) + \{S_{\mathrm{int},1,\mathrm{div}}^{\mathrm{CT}}, \mathcal{O}\}_0 - (s_0\mathcal{O})_{1,\mathrm{div}}^{\mathrm{CT}} = 0$ on both $W_{ILM}\overline{W}^{JMN}\bar{\phi}_N F^L$ and $W_{LMN}\overline{W}^{JMN}\bar{\phi}_I F^L$.
   - Computes all **five** standard-gauge $\Qstd$ cut triangles (`eq:amp-S1`–`eq:amp-S5-WWb`) with open $(I, J)$ along $\bar{\phi}_I \to I_1(p_1, C) \to I_2(p_2, E) \to \hat{\psi}_+{}^J$: reveals that $\log\frac{3}{2}$ **survives in raw $\Qstd$** when $(I, J)$ are open (both in the gauge commutator channel $[t_E, t_C]^J{}_I$ and in $\Gamma^{\mathrm{std}}_{\mathcal{O},W\overline{W}} = +J\frac{\mathrm{i}\sqrt{2}}{16\pi^2}(\log\frac{3}{2})W_{ILM}\overline{W}^{JMN}F^L\bar{\phi}_N$), and proves its exact $(\QBV + \delta_{\mathrm{susy}})$-exactness via the explicit homotopy primitive $\mathcal{H}_{\mathrm{Kon},I}{}^J(t)$ across all $t \in [0,1]$.
3. **All-derivative Gaussian nullity & explicit sector-by-sector evaluation of all 16 BPS pairs in $\Qsplit \to (\mathcal{E}_{\mathrm{hol}}, \bar{\partial}^*)$ (`sec4_diagrams.tex` §6.2, `lem:simplex-sectors`, `prop:allentries`, `verify_ch06_all_pairs.py`):**
   - Proves via $(\sigma^\mu)_{+\dot{e}_1}(\sigma_\mu)_{+\dot{e}_2} = -2\varepsilon_{++}\varepsilon_{\dot{e}_1\dot{e}_2} = 0$ that all Gaussian $(q')^{2s}$ ($s \ge 1$) contractions vanish at arbitrary holomorphic derivative orders $(m_1, m_2) \ge 0$ in $\Qsplit$ and $(\mathcal{E}_{\mathrm{hol}}, \bar{\partial}^*)$, yielding closed-form rational simplex moments (`eq:all-deriv-shift`), and verifies all 16 BPS pairs (`10` nonzero + `6` zero) sign-for-sign against `eq:all-16-general`.

> **Audit Request `Ch6-0`:** Please independently check every Grassmann sign, spinor-metric sign ($q_{-\dot{a}}q_+{}^{\dot{a}} = +q^2$, $\{\bar{F}_K, \bar{F}^{\ddagger J}\}_0 = -\delta_K{}^J$), and proper-time factor in `article_current/checks/verify_ch06_all_pairs.py` against the literal Chapter 5 action (`sec3_action_gauges.tex` eqs. `(5.2)–(5.5)`).

---

## Part II — Chapter 6 (`article_current/sec4_diagrams.tex`) Omitted / Compressed Calculations Needing Claude's Help

### 1. `[CLAUDE-AUDIT: Ch6-1]` Open-index Konishi gauge UV counterterms & cut poles for $\sigma \in [0, 1)$ (`\QLF \to \Qstd`)
- **Location:** `sec4_diagrams.tex`, §6.1, `eq:konishi-O-ct`.
- **What is missing:** At $\sigma = 1$ ($\Qstd$), the $(1-\sigma)$ gauge UV pole vanishes. However, for $\sigma \in [0, 1)$ (including Lorenz–Feynman gauge $\sigma = 0$) with **open** matter indices $(I, J)$, $s_0\mathcal{O}_{\mathrm{Kon},I}{}^J \supset \mathrm{i}g\mathfrak{c}^A(\bar{\phi}_K(t_A)^K{}_I\hat{\psi}_+{}^J - \bar{\phi}_I(t_A)^J{}_K\hat{\psi}_+{}^K) \neq 0$, so **all three** gauge UV counterterms in Lemma 4.3 (`eq:three-ct-div-lock`)—$s_0(\mathcal{O}_{1,\mathrm{div}}^{\mathrm{CT},\sigma})$, $\{S_{\mathrm{int},1,\mathrm{div}}^{\mathrm{CT},\sigma}, \mathcal{O}\}_0$, and $(s_0\mathcal{O})_{1,\mathrm{div}}^{\mathrm{CT},\sigma}$—are nonzero and must cancel the $1/\varepsilon$ / $\log\varepsilon$ UV poles of the $\sigma < 1$ gluon-exchange $\check{K}_\varepsilon$-cut Konishi triangles!
- **Task for Claude:** Compute explicitly at general $\sigma \in [0, 1]$ and open $(I, J)$ the UV-divergent $\check{K}_\varepsilon$-cut Konishi triangles and verify both `eq:three-ct-div-lock` and how their finite $\mathcal{O}(\varepsilon^0)$ remainder shifts $\Theta_{\mathrm{cov},\sigma,I}{}^J$ along $\sigma \in [0, 1]$.

### 2. `[CLAUDE-AUDIT: Ch6-2]` Standard-gauge $\Qstd$ ($t = 0$) higher-derivative ($m_1 + m_2 \ge 1$) UV counterterm cancellation on BPS pairs
- **Location:** `sec4_diagrams.tex`, §6.2, `lem:simplex-sectors` & `prop:allentries`.
- **What is omitted:** Our proof of `lem:simplex-sectors(2)` works in $\Qsplit$ and $(\mathcal{E}_{\mathrm{hol}}, \bar{\partial}^*)$, where internal propagators carry purely holomorphic $k_{+\dot{b}}$ numerators so $(\sigma^\mu)_{+\dot{e}_1}(\sigma_\mu)_{+\dot{e}_2} = 0$ kills all $(q')^{2s}$ Gaussian contractions at every derivative order $(m_1, m_2) \ge 0$. **In standard gauge $\Qstd$ ($t = 0$), this is NOT true!** Internal $\langle V_+ V_-\rangle$, $\langle\lambda_-\bar{\lambda}\rangle$, and $\langle\psi_-\bar{\psi}\rangle$ lines carry antiholomorphic loop momenta $q_{-\dot{b}}$, which contract against external holomorphic derivative factors $(-k_1)_{+\dot{c}_1}\cdots(+k_3)_{+\dot{d}_{m_2}}$ via $q_{-\dot{b}}q'_+{}^{\dot{b}} = +(q')^2 \sim \tau_{\mathrm{tot}}^{-1}$, generating **UV-divergent $\log\varepsilon$ (and power-divergent) $\check{K}_\varepsilon$-cut integrals** whenever $m_1 + m_2 \ge 1$!
- **Task for Claude:** Compute explicitly in $\Qstd$ ($t = 0$) at $(m_1, m_2) = (1, 0)$ and $(1, 1)$ (first on $\bar{\phi}_I\,\partial_{+\dot{c}}\hat{\psi}_+{}^J$, then on vector-bearing pairs $\mathfrak{c}^A\,\partial_{+\dot{c}}\hat{f}_{++,B}$ and $\bar{\phi}_I\,\partial_{+\dot{c}}\hat{f}_{++,B}$) both the UV-divergent $\check{K}_\varepsilon$-cut triangles AND the higher-derivative composite counterterms $\mathcal{O}^{(m_1,m_2),\mathrm{CT}}_{1,\mathrm{div}}(\varepsilon)$ in `eq:three-ct-div-lock`, showing explicitly how the UV poles cancel and the finite remainder reproduces the $(r_1, r_2)$ simplex moments of `eq:all-deriv-shift` modulo $(\QBV + \delta_{\mathrm{susy}})$!

### 3. `[CLAUDE-AUDIT: Ch6-3]` Complete diagram-by-diagram standard-gauge $\Qstd$ ($t = 0$) amplitudes and $h_{\mathrm{ac},0}^{(2)}\Theta_{t,t'}$ primitives for all vector-bearing BPS pairs
- **Location:** `sec4_diagrams.tex`, §6.2, `prop:allentries(2)` (`eq:two-leg-Theta-homotopy`).
- **What is compressed:** While §6.1 computes every $\Qstd$ diagram and $\mathcal{H}_{\mathrm{Kon},I}{}^J(t)$ explicitly for $(\bar{\phi}_I, \hat{\psi}_+{}^J)$, in §6.2 (`prop:allentries(2)`) the $(t, t')$-homotopy decomposition `eq:two-leg-Theta-homotopy` for the vector-bearing pairs—$(\mathfrak{c}^A, \hat{f}_{++,B})$, $(\bar{\phi}_I, \hat{f}_{++,B})$, $(\hat{\psi}_+{}^I, \hat{f}_{++,B})$, and $(\hat{f}_{++,A}, \hat{f}_{++,B})$—is proved structurally by affine propagator degree rather than displaying each individual $\Qstd$ gluon/gaugino/ghost cut triangle (with its $\pm\log\frac{3}{2}$ proper-time constants) and its explicit $h_{\mathrm{ac},0}^{(2)}\Theta_{t,t'}$ primitive in the manuscript conventions of Chapter 5.
- **Task for Claude:** Reconcile `stage24/report/paths_amplitudes.tex` (and your work on `origin/dot/physical-vector-sector-20261202` / `article_rewrite/ch06_one_loop.tex`) with the exact canonical unshifted BV conventions of Chapter 5 (`sec3_action_gauges.tex`), producing a runnable symbolic verification script for all 10 nonzero pairs in $\Qstd$ ($t = t' = 0$) and across $(t, t') \in [0,1]^2$!

### 4. `[CLAUDE-AUDIT: Ch6-4 & Ch6-5]` Standard-gauge 3-leg/4-leg gluon boxes across all pairs & $>2$-vertex acyclic $\Pac$ cycle vanishing
- **Location:** `sec4_diagrams.tex`, §6.3 (`prop:gauge-dressing`) & §6.4 (`prop:quartic-vertex-check`, `thm:bridge-bare`).
- **Task for Claude:**
  1. Extend explicit $\Qstd$ 3-leg and 4-leg gluon box/pentagon verification beyond $(\mathcal{O}_{\mathrm{Kon}}, \mathcal{O}_\omega, \mathcal{O}_\eta)$ to $(\hat{f}_{++,A}, \hat{f}_{++,B})$ and $(\mathfrak{c}^A, \hat{f}_{++,B})$.
  2. Supply a self-contained algebraic trace proof (`SCORE.md` item D3) that pure-contact $(K_L, P_{\mathrm{ac},0}, \dots, P_{\mathrm{ac},0})$ cycles with $m \ge 3$ cubic vertices vanish identically in $\Qsplit$ (confirming no oriented $\ge 3$-cycle exists in the directed $\mathrm{im}\,P_{\mathrm{ac},0} \to \text{cubic vertex}$ graph!).

---

## Part III — Chapter 3 (`article_current/sec3_dr_oneloop.tex`) Omitted / Compressed Calculations Needing Claude's Help

### 1. `[CLAUDE-AUDIT: Ch3-1]` Standalone symbolic replay of single-Majorana chiral-$\gamma_5$ BMHV across all 16 BPS pairs & higher derivatives
- **Location:** `sec3_dr_oneloop.tex`, §3.4 (`def:bmhv-general`, `lem:bmhv-general`, `eq:bmhv-pure-matter-diag`, `eq:bmhv-mixed-matter-diag`, `thm:bmhv-general`).
- **Crucial Context:** The scripts in `stage26/chiral/` used **sterile-partner** BMHV ($\mathcal{R} \oplus \overline{\mathcal{R}}$). Per author review (`C131`), §3.4 of `article_current/` uses a **single Majorana spinor** $\Psi_{\mathcal{A}}{}^I := (\psi_a{}^I, \delta^{IJ}\bar{\psi}^{\dot{a}}{}_J)_{\mathcal{A}}$ with chiral $\gamma_5$ gauge coupling (`eq:bmhv-chiral-cov`), which breaks $(d-4)$ BRST invariance for complex $\mathcal{R}$ via $\Delta_{\mathrm{BRST}}$ (`eq:bmhv-delta-brst`) and introduces intermediate non-covariant $\delta_{IJ}$ contractions that cancel between $\Delta_{\mathrm{SUSY}}$ and $\Delta_{\mathrm{BRST}}$.
- **Task for Claude:** Write a standalone symbolic BMHV script directly in the **single-Majorana chiral-$\gamma_5$** scheme (zero sterile partners!) to independently verify:
  1. Every individual diagram weight and non-covariant $\delta_{IJ}$ cancellation in `eq:bmhv-pure-matter-diag` and `eq:bmhv-mixed-matter-diag` (especially the $\mathcal{O}(\xi^2)$ $\Delta_{\mathrm{BRST}} \times S_{\lambda\mathfrak{c}'}$ box weight $2r_2(1-r_1-r_2)$ on $\hat{\psi}_+{}^I\hat{f}_{++,B}$);
  2. Exact cancellation of the optional antisymmetric hat-gluon coupling $-\frac{\mathrm{i}g}{4}(\delta_{IL}(t_A)^L{}_J - \delta_{JL}(t_A)^L{}_I)\bar{\Psi}^I\hat{\gamma}^m\hat{V}_m{}^A\Psi^J$ stated in `lem:bmhv-general(b)`;
  3. Explicit $(m_1, m_2) \ge 1$ higher-derivative gamma-trace evaluation in single-Majorana chiral-$\gamma_5$ BMHV.

### 2. `[CLAUDE-AUDIT: Ch3-2]` Open-index $\hat{f}_{++,A}\hat{f}_{++,B}$ four-vector BMHV boxes, explicit $\mathcal{O}(\mathfrak{c})$ terms in $\mathcal{B}_{\mathrm{glue}}^{(1)}$, and $g^3$ rational breakdown
- **Location:** `sec3_dr_oneloop.tex`, §3.2.2, `thm:bmhv-vs-hk(3)` (`eq:bmhv-ff`, `eq:bmhv-glueball-fullg`).
- **Task for Claude:** Supply the explicit diagram-by-diagram evaluation of:
  1. Open-colour-index $\hat{f}_{++,A}\hat{f}_{++,B} \to VVV\mathfrak{c}$ / $VV\bar{\lambda}$ BMHV boxes at order $g^3$ (connecting directly to your branch `origin/dot/physical-vector-sector-20261202`);
  2. The explicit $\mathcal{O}(\mathfrak{c})$ ghost terms written as `+ \mathcal{O}(\mathfrak{c})` in $\mathcal{B}_{\mathrm{glue}}^{(1)}$ (`eq:bmhv-glueball-fullg`) so $s_0\mathcal{B}_{\mathrm{glue}}^{(1)}$ is checked identically with nonzero $\mathfrak{c}$ and $\Phi^\ddagger$;
  3. The individual rational weights of the $g^3$ boxes and curvature triangles in panel `(b3)` of Figure 3.1 / Table 3.1.

### 3. `[CLAUDE-AUDIT: Ch3-3]` General off-shell external momenta ($p_{i,-\dot{a}} \neq 0$) at higher derivative orders $(m_1, m_2) \ge 1$ in BMHV
- **Location:** `sec3_dr_oneloop.tex`, §3.3.1, `lem:bmhv-feynman-cell` & `thm:bmhv-alld`.
- **Task for Claude:** `lem:bmhv-feynman-cell` restricts output momenta to $p_{i,-\dot{a}} = 0$ so $\bar{g}_{\mu\nu}$ contractions from $\int\frac{\mathrm{d}^d\ell}{(2\pi)^d}\frac{\hat{\ell}^2\bar{\ell}_\mu\bar{\ell}_\nu}{(\ell^2+\Delta)^4} = -\frac{\bar{g}_{\mu\nu}}{384\pi^2}$ drop out. At general 4D off-shell momenta ($p_1\cdot p_2 \neq 0$) and derivative orders $(m_1, m_2) \ge 1$, verify explicitly how those $\bar{g}_{\mu\nu}$ terms combine into $s_0$-exact EOM / higher-derivative operator counterterm shifts!

### 4. `[CLAUDE-AUDIT: Ch3-4]` Explicit $g^3$ BMHV covariantization boxes for COMPLEX matter representations $\mathcal{R}$
- **Location:** `sec3_dr_oneloop.tex`, §3.4.3, `prop:bmhv-matter-fullg` (`eq:bmhv-matter-g3-sum`).
- **What is omitted:** In `prop:bmhv-matter-fullg(1)`, the explicit $g^3$ diagram sum $\frac{13}{12} + \frac{1}{6} = \frac{5}{4}$ (`eq:bmhv-matter-g3-sum`) was evaluated for the **real adjoint trace** $\kappa^{AB}\bar{\phi}_A\hat{f}_{++,B}$ (where $\Delta_{\mathrm{BRST}} = 0$!), whereas general complex representations $\mathcal{R}$ in `prop:bmhv-matter-fullg(2)` were deduced by cohomology/parallel-transport rigidity rather than evaluating the $g^3$ $\Delta_{\mathrm{BRST}}$ boxes explicitly.
- **Task for Claude:** Evaluate explicitly all order-$g^3$ single-Majorana $(\Delta_{\mathrm{SUSY}} + \Delta_{\mathrm{BRST}} + \{S_d, \mathcal{O}\}_d)$ boxes and triangles on $\eta^{IB}\bar{\phi}_I\hat{f}_{++,B}$ and $\bar{\phi}_I(\mathcal{U}_{\mathrm{pt}}\hat{\psi}_+)^I$ for a genuinely complex representation $\mathcal{R}$ (verifying cancellation of all order-$g^3$ non-covariant $\delta_{IJ}$ contractions!).

### 5. `[CLAUDE-AUDIT: Ch3-5 & Ch3-6]` Direct 1-loop BMHV diagram check on a non-BPS / $\nabla_{-\dot{a}}$ composite & 2-loop BMHV ghost/derivative words
- **Location:** `sec3_dr_oneloop.tex` §3.3.3 (`thm:bmhv-nonbps`) & `appendix_dr_higherloop.tex` (`SCORE.md` item E4).
- **Task for Claude:**
  1. Supplement the homological proof $s_1(s_0\mathcal{W}) = -s_0(s_1\mathcal{W})$ of `thm:bmhv-nonbps` with an explicit 1-loop BMHV diagram evaluation on $\bar{\phi}_I\nabla_{-\dot{a}}\phi^I$ (exhibiting its explicit $s_0$-primitive and $\{\delta S_{\mathrm{fin}}^{(1)}, \mathcal{W}\}$ counterterm bracket).
  2. Extend `Appendix B` (`stage26/twoloop/`) from $\operatorname{tr}(\bar{\phi}[\bar{\phi}, \hat{\psi}_+])$ at zero derivatives to two-loop pure-SYM / ghost-sector / derivative words on $R_2$.

---

## Part IV — Chapters 7–9 (`Ch7-1`, `Ch8-1`, `Ch9-1`) Integration Tasks

- **`[CLAUDE-AUDIT: Ch7-1]` (`sec5_paqft_transfer.tex` §7.2, `thm:path`):** Compute the explicit two-loop gauge-homotopy primitive $u_2$ along $\Qstd \to \Qsplit$ (`SCORE.md` item D4).
- **`[CLAUDE-AUDIT: Ch8-1]` (`sec6_existence.tex` §8.2, `thm:comparison`):** Integrate the full general-$\mathcal{N}=1$ non-canonical Kähler $K(\Phi, \bar{\Phi})$, field-dependent gauge kinetic $f_{AB}(\Phi)$, and higher-derivative deformation cohomology from `stage32/`.
- **`[CLAUDE-AUDIT: Ch9-1]` (`sec7_supercharge.tex` §9.1, `thm:obs`):** Integrate the separated-point physical quantum BPS ring and antiholomorphic descent $\hat{G}_{\dot{a}}$ theorems from `stage33/`.
