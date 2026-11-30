# Stage 31, two loops: the letter-lowering part of $s_2$ in the standard gauge $G_0$, from genuine two-loop graphs

Workflow Steps 1–3 at two loops, heat-kernel regularization (Costello), manuscript component action of $\mathcal N=1$
SYM, standard gauge $G_0$ (all pieces $H+X+A_0$, every field on every line), for the part of $s_2$ that sends the three
letters of a word to two output letters with four holomorphic derivatives, i.e. the $\epsilon_+(u,v)^2$ structure.

## Result

For the five words computed, the standard-gauge sum of all two-loop graphs, every cut position included, equals the
Stage 24 fan value exactly:

| word $\mathcal O$ | output $(E(p_1),E'(p_2))$ | $24\,[Q_2]_{\epsilon(b,c)^2}$, $G_0$, all graphs | Stage 24 $C_s$ (`q2_fan.json`) | DR (Stage 26) |
|---|---|---|---|---|
| $\operatorname{tr}(\mathfrak f\mathfrak f\mathfrak f)$ | $(c,\mathfrak f)$ / $(\mathfrak f,c)$ | $+g^3$ / $-g^3$ | $+g^3$ / $-g^3$ | $+g^3$ / $-g^3$ |
| | $(\bar\phi,\Psi)$ / $(\Psi,\bar\phi)$ | $+\sqrt2g^3$ / $-\sqrt2g^3$ | $+\sqrt2g^3$ / $-\sqrt2g^3$ | not computed |
| $\operatorname{tr}(c\,\mathfrak f\mathfrak f)$ | $(c,c)$ | $g^3$ | $g^3$ | — |
| $\operatorname{tr}(\bar\phi\,\mathfrak f\,\Psi)$ | $(c,c)$ | $-\tfrac{\sqrt2}{2}g^3$ | $-\tfrac{\sqrt2}{2}g^3$ | — |
| $\operatorname{tr}(\bar\phi\bar\phi\,\mathfrak f)$ | — | $0$ (every graph, every cut) | $0$ | — |
| $\operatorname{tr}(c\,\bar\phi\,\Psi)$ | — | $0$ (every graph, every cut) | $0$ | — |

Units $(N/16\pi^2)^2$ per face, $\epsilon(b,c)^2$ factored out ($b=p_{1+}$, $c=p_{2+}$); $[Q_2]=(-1)^{\rm odd}R$ with $R$
the raw graph sum (odd source $\eta$), as in `stage24/q2_fan_analyze.py`. For $\operatorname{tr}(\mathfrak f\mathfrak f\mathfrak f)$
this is $s_2\operatorname{tr}(\mathfrak f\mathfrak f\mathfrak f)|_{3\to2}=(N/16\pi^2)^2\frac{g^3}{24}\epsilon(b,c)^2[c(p_1)\mathfrak f(p_2)-\mathfrak f(p_1)c(p_2)]
+(N/16\pi^2)^2\frac{\sqrt2g^3}{24}\epsilon(b,c)^2[\bar\phi(p_1)\Psi(p_2)-\Psi(p_1)\bar\phi(p_2)]$ per face, the DR value of
`stage26/twoloop` on the $c\,\mathfrak f$ outputs. There is **no discrepancy**. Table: `results.json` (`assemble.py`).

How it comes about, per topology (§3):
- **Fan.** The $G_0$ integrand equals the split-gauge one pointwise on the holomorphic plane, $W_c=C\,N_c$ for all five
  cut positions, so it integrates to $C/24$. Each cut position alone is transcendental; the logarithms cancel in the sum
  (exact per-cut values in §2.4).
- **Two "bubble" topologies** (two adjacent letters on one cubic vertex). Their integrands are **non-zero pointwise**
  in $G_0$, for 3 of 5 cut positions each and for all three non-zero words, with the same values in $G_{\rm split}$.
  Every one of these numerators contains a factor $\epsilon(q_e,q_{e'})$ of two momenta that meet at the bubble vertex.
  At the Kirchhoff saddle these momenta are parallel, so each graph integrates to **exactly zero**. The bubbles do not
  cancel against each other; each one vanishes by itself.
- **Four topologies with a quartic vertex.** Their numerators vanish identically on the holomorphic plane, for every
  word, cut and gauge.
- **No $\log(L/\varepsilon)$ appears in this projection.** Every non-zero integrand passes the proper-time power
  counting in all directions. The subtraction terms $-\hbar(s_1\mathcal O)_\varepsilon[L]$ and $-(s_0\mathcal O)_\varepsilon[L]$
  and the one-loop operator and action counterterms contribute nothing to the $3\to2$ projection (§4).
- **Byproduct.** In $G_{\rm split}$ the same two bubble topologies are pointwise non-zero too. Stage 24 computed only
  the fan, so its "fan only" statement needed this vanishing, which is shown here.

**Extension (second pass, §6).**
- **All derivative orders.** For every cut $c$, $U^{-2}N_c=\epsilon^2\,t_c\,t_{k_0}t_{k_1}t_{k_2}/U^4$ (exact). Through the
  inverse Kirchhoff map, each cut integral is the flat measure on the chamber of $R_2$ in which that line is shortest,
  and the five chambers tile $R_2$.
  - So in $G_0$ the fan formula $\int_{R_2}(\epsilon\partial\otimes\partial)^2E(\zeta)E'(\zeta')$, with the output points
    $\zeta,\zeta'$, holds for derivatives or exponential sources of any order.
  - The saddle evaluation stays exact: the numerator has degree $4+d$, so no $\langle q_+q_-\rangle$ term reaches this
    structure.
  - The 14 moments of degree $\le2$ agree with the exact flat moments to $1.7\cdot10^{-13}$, and with q2general's
    independent $R_2$ moments exactly.
- **Per-cut values derived exactly** (Mathematica), with sum $1/24$.
- **Superpotential.** Four more words, including pure $g^2\bar y$ ones, agree with Stage 24.
- **General colour.** Colour factorization, and the direct non-planar test (182 rows over genus-0 and genus-1 ribbon flows, all equal to the colour-weighted planar constant).
- **Proofs.** The bubble lemma (Kirchhoff part general, numerator part by form degree), the vanishing of the quartic
  topologies (dimension and ghost counting), and the vanishing of all subtraction terms at every derivative order.
- **No mismatch anywhere.**

## 1. What was computed

- **Words.** $\operatorname{tr}(\mathfrak f\mathfrak f\mathfrak f)$, $\operatorname{tr}(c\mathfrak f\mathfrak f)$ and
  $\operatorname{tr}(\bar\phi\mathfrak f\Psi)$, which are non-zero in Stage 24 (letters `b b b`, `c b b`, `g b be`).
  $\operatorname{tr}(\bar\phi\bar\phi\mathfrak f)$ and $\operatorname{tr}(c\bar\phi\Psi)$, which are zero (`g g b`, `c g be`).
  Each is written $\operatorname{tr}(X_0X_1X_2Z)$ with a spectator $Z=\bar\phi$ at $p_0$, as in `q2_fan.py`. Derivative
  order 0, planar colour (one face per loop).
- **Graphs.** Every connected two-loop graph in which the three letters are contracted once each, with cubic and
  quartic vertices of the manuscript action, and two external legs projected on the holomorphic zero-form letters
  (`topologies.py`; §2.1).
- **Lines.** Each graph, each gauge ($G_0$; $G_{\rm split}$ as control) and each cut line: $\check K_\varepsilon$ on the
  cut line, $P(\varepsilon,L)$ on all others, $\varepsilon\to0$ at fixed $L$.
- **Projection.** The $(2,2)$ coefficient in the external holomorphic momenta is taken on the holomorphic plane, where
  $p_{-\dot a}=0$ for all external momenta (§2.3).

## 2. Method

### 2.1 Graphs (`topologies.py`)

- **Counting.** With $L=2$, three letter darts on $\mathcal O$ and two external legs,
  $2I+2=3+3n_3+4n_4$ and $I=V-1+L$ with $V=n_3+n_4+1$, so $n_3+2n_4=3$: either three cubic vertices (5 lines) or one cubic and one
  quartic vertex (4 lines).
- **Enumeration.** All perfect matchings, identified up to relabelling of interaction vertices. Kept are graphs that
  are connected, bridgeless and free of self-loops (bridges and tadpoles: §4). This leaves **21 graphs**.
- **Planar embeddings.** Ribbon graph with an extra vertex for the external legs. $\mathcal O$ has the fixed cyclic order
  $X_0X_1X_2Z$, and the output colours are those of `q2_fan` ($E=(0,1)$, $E'=(1,2)$, $Z=(2,0)$). Genus 0 then gives two
  inner faces ($N^2$). **7 planar diagrams** survive, each with exactly one embedding:

| # | lines | $E$, $E'$ at | name |
|---|---|---|---|
| 0 | $X_0$–$a_0$, $X_1$–$a_2$, $X_2$–$a_1$, $a_0$–$a_2$, $a_1$–$a_2$ | $a_0$, $a_1$ | fan |
| 1 | $X_0$–$a_0$, $X_1$–$a_2$, $X_2$–$a_2$, $a_0$–$a_1$, $a_1$–$a_2$ | $a_0$, $a_1$ | bubble A ($X_1X_2$ on one cubic vertex) |
| 2 | $X_0$–$a_2$, $X_1$–$a_2$, $X_2$–$a_1$, $a_0$–$a_1$, $a_0$–$a_2$ | $a_0$, $a_1$ | bubble B ($X_0X_1$ on one cubic vertex) |
| 3 | $X_0$–$a_0$, $X_1$–$w$, $X_2$–$w$, $a_0$–$w$ | $a_0$, $w$ | quartic, $X_1X_2$ on $w$ |
| 4 | $X_0$–$w$, $X_1$–$w$, $X_2$–$a_0$, $a_0$–$w$ | $w$, $a_0$ | quartic, $X_0X_1$ on $w$ |
| 5 | $X_0$–$a_0$, $X_1$–$a_0$, $X_2$–$w$, $a_0$–$w$ | $w$, $w$ | quartic, $X_0X_1$ on $a_0$ |
| 6 | $X_0$–$w$, $X_1$–$a_0$, $X_2$–$a_0$, $a_0$–$w$ | $w$, $w$ | quartic, $X_1X_2$ on $a_0$ |

The other 14 graphs have no genus-0 embedding with these colours. Each is either non-planar (order $1/N^2$) or the
mirror image of a planar graph for the opposite output order. The mirror images carry the same coefficient with
$p_1\leftrightarrow p_2$, and that coefficient is already covered because $E$ and $E'$ run over all letters.

### 2.2 Amplitudes (`graphs.py`)

- **Conventions.** Those of `stage24/q2_fan.py`, generalized to any graph:
  - a vertex is $S_{\rm int}$ restricted to its modes, with both colour orientations through the commutators and the
    colour fixed by the embedding;
  - the cut line is $-\Delta$; every other line is $-\frac12[d_G,\Delta]_+$ with $G=G_0$, $G_{\rm split}$ (or $G_H$);
  - external legs are $\pi$-projected onto the zero-form letter coordinates;
  - an odd word carries the source $\eta$.
- **Sign rules.** Applying $-\Delta$ to the product $\mathcal O\,S\cdots S$ produces the BV signs automatically:
  $+\{S,\mathcal O\}_{\check K}$ for a cut next to $\mathcal O$, and $-\frac12\{S,S\}_{\check K}$ for a cut between two
  vertices, where the $\frac12$ cancels against the two choices of the antifield vertex.
  - Relative to `q2_fan` (three vertices), a graph with $n_v$ interaction vertices carries $(-1)^{3-n_v}$, which is
    $-1$ for the quartic graphs. This sign never matters here, since those graphs vanish.
  - All five fan cut positions give the same constant and positive integrals, so the rule is consistent (§2.4).
- **Overall sign convention.** All numbers here, Part I and §6, are in the Stage 23/24 engine convention:
  - vertices are $+S$ restricted to modes;
  - lines are `MC.physical_propagator`, and the cut is $-\Delta$;
  - the s-value is $[Q_2]=(-1)^{\rm odd}R$, as in `q2_fan_analyze.py`.

  This is the convention of `q2_fan.json`, `s2_results.json` and the calibrated chain $S\,M\,S\,M\,S$ of `qn_closed.py`,
  and the Stage 26 DR comparison was made in it. The Stage 31 one-loop run finds that `physical_propagator` is minus the
  article's $\partial_P$, so with vertex factors from $e^{-S/\hbar}$ the one-loop $s_1$ is minus the engine output.
  - At two loops the conversion to the article's convention is one overall factor $\pm1$, the same for every graph,
    cut and word. It is not determined here.
  - It does not affect any comparison in this folder: Stage 24, Stage 26 and q2general's planar check all use the
    engine convention.
  - It does not affect any relative sign between graphs. Among these, the sign $(-1)^{3-n_v}$ of the quartic graphs
    comes from the expansion of $e^{-S/\hbar}$.
- **Contraction order.** The order of vertices minimizes the number of open lines. An amplitude then costs 2–40 s at
  numerical momenta, with about 0.3 GB per process; the natural order took more than 5 minutes for one amplitude.
- **Quartic vertices.** These are not in `stage23/manuscript_cubic.py` and were added:
  $-\frac{g^2}4\sum_{\mu\nu}\operatorname{tr}([V_\mu,V_\nu]^2)$ and $-g^2\sum_\mu\operatorname{tr}([V_\mu,\bar\phi][V_\mu,\phi])$.
  No antifield enters at quartic order. **Check** (`cme_quartic.py` → `out/cme_quartic.json`): at generic momenta,
  $Q S_4+\frac12\{S_3,S_3\}_0=0$ holds exactly on four external modes, with 528 monomials cancelling; with the opposite
  relative sign it fails. This fixes the normalization of the quartic vertices.
- **The $O(\xi^2)$ gaugino–antighost mixing.**
  - In this heat-kernel formulation it is not a separate vertex. The $\xi$-linear quadratic terms (including
    $\partial\bar\lambda\,c'$ from the gauge fermion) are part of the free differential $M$.
  - $P=G_0\int K$ uses $[M,G_0]=q^2$ with the full twisted $M$ (`manuscript_free.py`, check `standard_gauge_Laplacian`).
  - The $\xi$-dependent cubic vertices, e.g. $[V,\bar\lambda]c'$, are in $S_{\rm int}$.
  - The ghost-output words ($\operatorname{tr}(c\mathfrak f\mathfrak f)\to cc$, $\operatorname{tr}(\bar\phi\mathfrak f\Psi)\to cc$)
    agree with the calibrated $Q_2$ of Stage 24. That $Q_2$ is fixed by $Q_0$ and the one-loop densities, which Stage 25
    matched to DR including the $O(\xi^2)$ mixing. This is a consistency check of the treatment, not an independent
    two-loop derivation: Stage 26 did not compute ghost outputs at two loops.
- **Validation** (`test_fan.py`). On the fan, for $\operatorname{tr}(\mathfrak f\mathfrak f\mathfrak f)$ in
  $G_{\rm split}$, the generic engine reproduces `q2_fan.py` **exactly, amplitude by amplitude**, at the same momenta for
  all 5 cut positions. This is part (a) of the normalization check; for the rest see §2.4.

### 2.3 Reduction to the holomorphic plane (`integ.py`, `scan_generic.py`)

**Lemma.** Put the external momenta on the holomorphic plane, $p_{i,-\dot a}=0$, so that $p_i\cdot p_j=0$. Suppose the
projected numerator $N$ of a graph has total momentum degree 4. Then the $(2,2)$ part of its loop integral is

$$
I_{\Gamma,c}=\Big(\frac1{16\pi^2}\Big)^2\int\prod_{e\ne c}d t_e\;\Big[U^{-2}\,N(\bar q(t))\Big]^{t_c=\varepsilon}_{t_c=0},
\qquad t_e\in[\varepsilon,L],
$$

with $\bar q(t)$ the Kirchhoff (saddle) momenta and $U$ the first Symanzik polynomial.

*Proof.*
1. At the saddle the Gaussian exponent is a combination of $p_i\cdot p_j$, which vanishes on the plane. The saddle
   momenta are holomorphic.
2. The covariance pairs only $q_{+\dot a}$ with $q_{-\dot b}$, because $\sum_\mu\sigma^\mu_{+\dot a}\sigma^\mu_{+\dot b}=0$.
3. Hence the $p^4$ coefficient of $\langle N\rangle$ comes from terms without pairings, which is $N(\bar q)$. A pairing
   removes two powers of momentum.

$\square$

**Checks of the hypothesis.**
- **Degree 4** (`scan_generic.py` → `out/generic_d*.json`, `out/degree_summary.json`). For generic real momenta,
  $W(2p)=16\,W(p)$ holds for every non-zero row of diagrams 0, 1 and 2 in $G_0$, and of diagrams 1 and 2 in
  $G_{\rm split}$, for $\operatorname{tr}(\mathfrak f\mathfrak f\mathfrak f)$ and $\operatorname{tr}(\bar\phi\mathfrak f\Psi)$.
  For the fan in $G_{\rm split}$ the same follows from Stage 24's $W_c=C\,N_c$ at generic momenta. So the $G_0$
  numerators have **no** higher-degree, power-divergent part.
  - The quartic diagram 3 vanishes on projected legs even at generic real momenta, in both gauges, for both words.
- **SU(2) structure.** On the plane every momentum is $x\,b+y\,c$. $N$ is invariant under $SU(2)_{\dot a}$, so it is a
  polynomial in the coordinates times $\epsilon(b,c)^2$, and with $p_1=b$, $p_2=c$ the bidegree $(2,2)$ is automatic.
- **Units.** As in Stage 24, the unit per loop is $1/16\pi^2$ and the colour factor is per face.

### 2.4 Proper-time integrals (`integ.py`, `cutint.py`)

**Rescaling.** With $t=\varepsilon u$,
$I(\Lambda)=\int_{[1,\Lambda]^4}[F(1,u)-F(0,u)]\,d^4u$, where $\Lambda=L/\varepsilon$, $F=n(u)/U^6$ is homogeneous of
degree $-4$, and $n=U^4N(\bar q)$ is a polynomial of degree 8.

**Projective form.** From $F(1)-F(0)=\int_0^1\partial_0F$ and $u=\rho x$:

$$
I(\infty)=\int_{x\in\Delta^4,\ x_0\le\min_r x_r}\partial_0F(x)\,\log\frac{\min_rx_r}{x_0}\,d^4x .
$$

The two-loop analogue of Lemma `lem:cut-integrals` is the chamber of the simplex in which the cut line is shortest.
For finite $\Lambda$ the weight is $\min\big(\log(x_{\min}/x_0),\ \log\Lambda+\log(x_{\min}/x_{\max})\big)_+$.

**Numerics** (`cut_integral_sd`).
- 24 ordered sectors $x_0=a\le x_s=1\le x_{\pi_1}\le x_{\pi_2}\le x_{\pi_3}$. In them the integrand
  $(-\log a)\,v_1v_2^2v_3^3\,\partial_0F(Y)/S^5$ is bounded with product-type singular strata.
- Tensor tanh-sinh quadrature in 4 variables, nodes cut at $10^{-14}$, float64.

**Precision** (`fan_ref_sd.py` → `out/fan_ref_sd.log`). On the fan numerators $N_c$ of `q2_fan`:

| grid $n$ | 16 | 20 | 30 | 40 |
|---|---|---|---|---|
| $24\sum_cI_c-1$ | $-1.0\cdot10^{-5}$ | $8\cdot10^{-7}$ | $4.5\cdot10^{-11}$ | $-3.5\cdot10^{-14}$ |

**Fan, per cut, identified exactly** (PSLQ on 13 digits, basis $1,\log2,\log3$):

$$
I_{k_0}=I_{k_2}=\tfrac{27\log3-41\log2-1}{72},\quad I_{k_1}=\tfrac{24\log3-36\log2-1}{72},\quad I_{r_1}=I_{r_2}=\tfrac{3+59\log2-39\log3}{72},
\qquad\sum_c I_c=\tfrac{3}{72}=\tfrac1{24}=\operatorname{vol}R_2 .
$$

The sum is exactly $1/24$, so the logarithms cancel between cut positions. Through `C = 24 [Q_2]` this is the
normalization check (a). The same values come out of the engine-generated $G_0$ numerators for
$\operatorname{tr}(\mathfrak f\mathfrak f\mathfrak f)$, cuts $L_0$ and $L_1$ (`integrate_diag.py` → `out/int_d0.json`):
$0.00338190820946113$ and $0.005741617053841685$.

### 2.5 Pipeline

| step | script → output | what it does |
|---|---|---|
| 1 | `scan.py` → `out/scan_d*.json`, `out/scan_summary.json` (`analyze_scan.py`) | all 7 diagrams × 5 words × {$G_0$, $G_{\rm split}$} × all cuts at a generic rational point of the holomorphic plane, exact $\mathbb Q(i,\sqrt2)$ |
| 2 | `symnum.py` → `out/sym_d*.json` | for the non-zero non-fan rows (and two fan cuts), the numerator as an **exact polynomial** in the loop coordinates $(\kappa_1,\kappa_2,\ell_1,\ell_2)$ ($k=\kappa_1b+\kappa_2c$, $l=\ell_1b+\ell_2c$, $p_1=b$, $p_2=c$) |
| 3 | `integrate_diag.py` | routing, saddle, $n(t)$, power counting, integrals |
| 4 | `assemble.py` → `results.json` | totals and comparison |

## 3. Results per topology ($G_0$)

| # | topology | pointwise non-zero cuts (each non-zero word) | integrated contribution |
|---|---|---|---|
| 0 | fan | all 5 | $C/24$; $W_c=C\,N_c$ at the point for all cuts in $G_0$ and $G_{\rm split}$; $N=C\,N_c$ as exact polynomials (cuts $L_0$, $L_1$, $\operatorname{tr}(\mathfrak f\mathfrak f\mathfrak f)$) |
| 1 | bubble A | $L_0$ ($X_0$ line), $L_3$, $L_4$ (the path $a_0a_1a_2$); zero on the bubble lines $L_1$, $L_2$ | **0 exactly**: in all 9 rows $N=(\text{linear})\times\epsilon(q_{L_4},q_{L_1})$, so $n(t)\equiv0$ |
| 2 | bubble B | $L_2$ ($X_2$ line), $L_3$, $L_4$; zero on the bubble lines $L_0$, $L_1$ | **0 exactly**: in all 9 rows $N=(\text{linear})\times\epsilon(q_{L_0},q_{L_1})$, so $n(t)\equiv0$ |
| 3–6 | quartic vertex | none (all words, cuts, gauges); diagram 3 is zero even at generic real momenta ($G_0$, $G_{\rm split}$; two words) | 0 |

**Bubble topologies.**
- *Why $n\equiv0$.* For two lines $e,e'$ joining the same two vertices, stationarity around the cycle $e\,e'$ gives
  $t_e\bar q_e=t_{e'}\bar q_{e'}$ at every $t$, including $t_c=0$. So $\bar q_e\parallel\bar q_{e'}$, and the third line
  at the cubic bubble vertex carries $-(\bar q_e+\bar q_{e'})$, parallel as well.
- *What was found.* Every computed bubble numerator factors as $\epsilon(\cdot,\cdot)\times\epsilon$(two momenta at the
  bubble vertex). Examples for $\operatorname{tr}(\mathfrak f\mathfrak f\mathfrak f)\to c\,\mathfrak f$:
  - diagram 1, cut $L_0$: $(\kappa_1-1)(\kappa_1\ell_2-\kappa_2\ell_1+\ell_1-\ell_2)=\epsilon(q_{L_3},p_2)\,\epsilon(q_{L_4},q_{L_1})$;
  - diagram 2, cut $L_2$: $-(\kappa_2+\ell_2)\,\epsilon(k,l)$, where $k=q_{L_0}$ and $l=q_{L_1}$ are the two bubble lines.
- *Same letter structure as the fan.* For each cut, the bubble numerator is $C(\text{word})$ times one universal
  polynomial $B_c(\kappa,\ell)$, with the same constant $C$ as the fan. Example: diagram 1, cut $L_4$ gives
  $N=C\cdot\big(-\kappa_2\,\epsilon(q_{L_4},q_{L_1})\big)$, with raw $C=g^3$ ($\operatorname{tr}\mathfrak f\mathfrak f\mathfrak f\to c\,\mathfrak f$),
  $-g^3$ ($\operatorname{tr}c\mathfrak f\mathfrak f\to cc$) and $\frac{\sqrt2}2g^3$ ($\operatorname{tr}\bar\phi\mathfrak f\Psi\to cc$).
  This is the Stage 24 factorization into a letter tensor times a scalar form, now for a non-fan graph.
- *Status.* The factorization is computed for each row, not derived in general. The vanishing of every computed row is
  exact (`results.json`, "bubble diagrams: n(t) = U^4 N(saddle)").
- *Off the plane.* The bubble-line cuts ($L_1$, $L_2$ in diagram 1; $L_0$, $L_1$ in diagram 2) vanish even at generic
  real momenta (`out/degree_summary.json`).

**$G_0$ against $G_{\rm split}$.** At the generic holomorphic point, all 7 diagrams × 5 words × all cuts agree
(`out/scan_summary.json`, "G0 == GS"). For the three bubble-A rows of $\operatorname{tr}(\mathfrak f\mathfrak f\mathfrak f)$
the exact polynomials agree as well (`results.json`). The $X$ and $A_0$ pieces of $G_0$ thus drop out pointwise in this projection for
every graph, not only for the fan (Stage 24 `fan_paths`).

## 4. Counting arguments: what can and cannot enter the $3\to2$ projection

All statements below are for the coefficient of $E(p_1)E'(p_2)Z(p_0)$ of bidegree $(2,2)$ on the holomorphic plane, in
Costello's minimal scheme (counterterms purely singular in $\varepsilon$), following the recursion `eq:sn-recursion`
and `eq:two-loop-ct-terms`.

1. **Letters left uncontracted.** Suppose a letter of $\mathcal O$ is itself an output leg. The rest of the graph then
   depends on a single external momentum. An $SU(2)_{\dot a}$-invariant polynomial in one null-plane vector has no
   $\epsilon$ (since $\epsilon(p,p)=0$), so its bidegree is $(0,4)$ or $(4,0)$ and it vanishes. Hence only graphs that
   contract all three letters contribute.
2. **Tadpoles.** A self-loop at an interaction vertex vanishes by colour, $f^{abb}=0$. A self-loop at $\mathcal O$ is
   attached through a bridge (see 3).
3. **Bridges.**
   - (a) A bridge that cuts off the two external legs is a tree branch; it is removed by $[\cdot]_{\rm loc}$, being a tree
     dressing of a one-field term of $s_2\mathcal O$.
   - (b) Loop–bridge–loop with the cut in the $\mathcal O$-loop. On the plane the bridge carries a null momentum, the
     $\mathcal O$-loop equals the local $s_1\mathcal O$ vertex up to $O(1/\Lambda)$, and the graph cancels against the
     same graph in $\hbar(s_1\mathcal O)_\varepsilon[L]$.
   - (c) The cut in the loop that avoids $\mathcal O$. This is the one-loop bulk master-equation defect attached to
     $\mathcal O$, item (iii) and the second line of `eq:two-loop-ct-terms`, and it tends to 0.
   - (d) A cut on a bridge gives $\check K_\varepsilon(p)=e^{-\varepsilon p^2}-1=0$ exactly on the plane.
4. **No $\log(L/\varepsilon)$.**
   - For every non-zero $(\text{diagram},\text{cut})$ the degree of $F(1,\lambda u_S)-F(0,\lambda u_S)$ is
     $\omega_S<-|S|$ for every set $S$ of propagator lines (`integrate_diag.power_counting`). So $I(\Lambda)$ converges
     with no $\log\Lambda$, and the limit is $L$-independent.
   - Fan: all 15 sets for each of the 5 cuts (`powercount_fan.py` → `out/powercount_fan.json`). The marginal sets,
     with $\omega_S+|S|=-1$, are the outer bubbles $\{k_2,r_2\}$ and $\{k_0,r_1\}$ and the 4-sets: one power better
     than logarithmic.
   - Bubble diagrams: $n\equiv0$, so the statement is trivial.
5. **$-\hbar(s_1\mathcal O)_\varepsilon[L]$.**
   - Its graphs in this projection are $P$-dressings of the local vertex $s_1\mathcal O$. By Euler counting, either the
     3-field density term followed by a bubble that merges two fields, or the raw 2-field term followed by a triangle or
     a quartic bubble.
   - Each such graph is the region of one of the two-loop diagrams above in which the cut loop $\gamma\ni\mathcal O$ is
     short. Its integrand is the leading term $F^{(0)}_\gamma=\lim_\lambda\lambda^{n_o}F(u_\gamma,\lambda u_o)$.
   - By 4, $\omega_{S}+|S|<0$ for $S=$ the outer lines of every such $\gamma$, so $F^{(0)}_\gamma=0$. Hence **every
     subtraction graph vanishes**, finite part included, not only its logarithm.
   - Example (fan, cut $k_0$, $\gamma=\{k_0,r_1,k_1\}$). Shrinking $\gamma$ turns the outer lines $k_2$ and $r_2$ into a
     bubble of the reduced graph $\Gamma/\gamma$. At its saddle $\bar k_2\parallel\bar r_2$, so the factor
     $\epsilon(k_2,r_2)$ of $N_{k_0}=\epsilon(k_1,r_1)\,\epsilon(k_2,r_2)$ vanishes at leading order.
6. **$-(s_0\mathcal O)_\varepsilon[L]$.** Its $P$-graphs are identical to the contact-cut graphs $(Q+\delta)\mathcal O^B+\{S^B,\mathcal O^B\}_0$
   dressed by $e^{\hbar\partial_P}$ and cancel them. What remains are its tree counterterms $(s_0\mathcal O)^{\rm CT}_{1,2}$,
   which are purely singular and have no finite part.
7. **One-loop counterterms.**
   - $\mathcal O_1^{\rm CT}$ and $S^{\rm CT}_{1,{\rm div}}$ enter as tree contact terms (purely singular). They also enter
     in one-loop cut graphs: a singular coefficient times a finite cut integral, with no $\varepsilon^0$ term. Or they
     enter $P$-dressed: $\log\varepsilon\times(a\log\Lambda+b)$, again with no $\varepsilon^0\log^0\varepsilon$ term.
   - Their singular parts cancel among themselves by finiteness, which was not checked here.
   - The one-loop combination $s_0(\mathcal O_{1,\rm div}^{\rm CT})+\{S^{\rm CT}_{1,\rm div},\mathcal O\}_0-(s_0\mathcal O)^{\rm CT}_{1,\rm div}$
     is zero anyway, because the one-loop cut graphs are finite (`eq:three-ct-div-lock`).
   - A finite action counterterm $S_{1,{\rm fin}}$, if the QME needs one, could enter as finite × finite only through a
     one-loop cut graph containing $\mathcal O$, one $S_{1,\rm fin}$ vertex and the three letters. Counting gives
     $v_f+n_3=3$, and every solution is a bridge or tadpole as in 2–3, so it does not contribute.
   - $\{S_{1,\rm fin},\mathcal O\}_0$ dressed by a $P$-loop cancels against the same graph in $\hbar(s_1\mathcal O)_\varepsilon[L]$.
8. **Quartic graphs** are zero on the plane (computed). This is consistent with dimension counting: with four lines the
   numerator has degree $2(n-3)=2<4$ in the scale-invariant sector.

So the $3\to2$ projection of $s_2$ in $G_0$ is the sum of the two-loop cut graphs of §3, with nothing to subtract.

## 5. Open, and the limits of what is shown

This section is updated for the extension (§6). Statuses: **proved**, **computed** (with how), or **open**.

- **Proved.**
  - The Kirchhoff bubble lemma (§6.4a).
  - The vanishing of the quartic topologies at every derivative order, by dimension and ghost counting (§6.4b).
  - The fan identity $U^{-2}N_c=t_c\prod t_k/U^4$ (exact algebra) and the theorem "heat-kernel cut measure = flat
    measure on $R_2$" (§6.1). Hence the fan formula at all derivative orders, no $\log(L/\varepsilon)$, and the
    vanishing of every $-\hbar(s_1\mathcal O)_\varepsilon[L]$ subtraction graph (§6.4d).
  - The per-cut values in closed form and their sum $1/24$ (exact Mathematica integration plus the chamber argument).
- **Computed, not proved.**
  - **The numerator structure in $G_0$.** Two facts rest on single-point tests: that the $G_0$ projected numerators
    equal the split/twisted ones on the holomorphic plane, and hence that the fan constant $C$ is the same for every
    cut and that bubble numerators carry the vanishing $\epsilon$ factor. These are exact rational arithmetic at one
    generic point, a polynomial identity test, for all diagrams, words, cuts and both gauges.
  - Exact polynomials exist for 21 bubble rows and for fan cuts $L_0$, $L_1$. The symbolic fan run for $L_2$ hit the
    2.5 GB guard and was stopped.
  - In the holomorphic theory the bubble factor is proved by form degree (§6.4a). A proof for $G_0$ itself would need
    the Stage 24 gauge transport made pointwise for every graph.
  - **Degree $4+d$.** Checked at one generic real point on the nonzero rows: diagrams 0–2 in $G_0$ (1 and 2 also in
    $G_{\rm split}$), two words, derivative patterns up to order 2. By §6.4b the degree is then fixed for every graph
    with the same external data.
  - **Superpotential words.** Single-point tests only.
  - **Non-planar colour.** The engine computed every ribbon embedding of the fan (§6.5) at one point and one cut per
    embedding. The general-colour statement then follows from colour factorization of the Feynman rules.
- **Open.**
  - The cancellation of the purely singular counterterm parts among themselves (§4.7) is implied by finiteness and
    was not computed. Finite action counterterms are excluded from this projection by counting only.
  - No direct heat-kernel run was made with a non-adjoint representation or with $\mathfrak{su}(N)$ structure
    constants inserted into the engine. Those cases rest on colour factorization plus the ribbon test of §6.5.
  - No covariant completion ($g[V_+,\cdot]$ in $D_+$) was computed; it acts on 4-letter words.
  - Words: 9 of 64 (5 at order 0 in Part I, 4 superpotential words), and derivative orders through 2 on three words.
    All 64 words follow from the same constants $C$ only through the colour-stripped fan argument.

## 6. Extension: all derivative orders, the superpotential, general colour, and proofs

### 6.1 The fan integrand and its cut measure, exactly

**Identity** (`fan_measure.py`, exact sympy, all five cuts). At the Kirchhoff saddle the holomorphic fan numerator
satisfies

$$
U^{-2}N_c(\bar q)=\epsilon(p_1,p_2)^2\,\frac{t_c\,t_{k_0}t_{k_1}t_{k_2}}{U^4}\qquad(c=k_0,k_1,k_2,r_1,r_2).
$$

The integrand carries a factor $t_c$, so the contact part $-K_0$ of the cut ($t_c=0$) vanishes identically. Shorting
the cut line creates a bubble, and the bubble's $\epsilon$ factor is in $N_c$.

**Theorem (cut measure = flat measure on $R_2$).** Let $f$ be any bounded function of the spoke currents
$\bar q_r=\alpha_rp_1+\beta_rp_2$. Then

$$
I_c[f]:=\int_{[\varepsilon,L]^4}\Big[U^{-2}N_c\,f\Big]^{t_c=\varepsilon}_{t_c=0}
=\int_{R_2\,\cap\,\{t_c\le t_e\le\Lambda t_c\}}f\,d^2\alpha\,d^2\beta\ \xrightarrow{\Lambda\to\infty}\ \int_{R_2^{(c)}}f,
\qquad \sum_cI_c[f]=\int_{R_2}f\,d^2\alpha\,d^2\beta,
$$

where $R_2^{(c)}$ is the region of $R_2$ in which line $c$ has the smallest Kirchhoff proper time.

*Proof.*
1. Use the inverse Kirchhoff map of Prop. `prop:sn-fan`: $t_r=\tau/\nu_r$, $u_r=\tau\mu_r/(\nu_{r-1}\nu_r)$,
   $U=\tau^2/\prod\nu$, and $J=|\partial(t,u)/\partial(\tau,\alpha,\beta)|=\tau^4/\prod\nu^3$.
2. The identity gives $G_c\,J=t_c/\tau$.
3. At fixed $(\alpha,\beta)$, $t_c\propto\tau$, so the slice $t_c=\varepsilon$ carries
   $d^4t_{e\ne c}=J\,(\tau/t_c)\,d^2\alpha\,d^2\beta$. Hence $G_c\,d^4t=d^2\alpha\,d^2\beta$.
4. The box $t_e\in[\varepsilon,L]$ becomes $t_c\le t_e\le\Lambda t_c$, which is a homogeneous condition on
   $(\alpha,\beta)$.
5. As $\Lambda\to\infty$ these regions increase to the chambers "$c$ shortest", and the chambers partition $R_2$.

$\square$

The limit is monotone, so **no $\log(L/\varepsilon)$ appears at any derivative order**. This is the two-loop analogue
of Lemma `lem:cut-integrals`(3) (one loop: "the chamber where the cut line is the shortest").

**Checks.**
- Monte Carlo of the chamber volumes, $4\cdot10^6$ points: agrees with every per-cut $I_c$ within $1.6\sigma$
  (statistical error $1.5$–$3\cdot10^{-5}$).
- All 14 moments of degree 1 and 2 in $(\alpha_{1,2},\beta_{1,2})$. The heat-kernel sum over the five cuts
  (`cutint`, grids $n=26,34$) equals the exact flat moments to $\le1.7\cdot10^{-13}$ (`out/fan_measure.json`).
- The exact flat moments, from my $\rho$-parametrization of $R_2$, agree with the independent published
  current-division coordinates in `stage31/q2general/region.json`: all 14 equal.

**Per-cut values, derived** (`exact/fan_exact.wl`, Mathematica 15, exact). Series lines are merged, and
$G_c=t_c\prod t_k/U^4$ on the theta graph $U=AB+C(A+B)$ reduces to elementary two- and three-fold integrals:

$$
I_{k_0}=I_{k_2}=\tfrac{27\log3-41\log2-1}{72},\qquad I_{k_1}=\tfrac{-1+6\log\frac{81}{64}}{72},\qquad
I_{r_1}=I_{r_2}=\tfrac{3+59\log2-39\log3}{72},\qquad\textstyle\sum_cI_c=\tfrac1{24}.
$$

These are the PSLQ values of §2.4, now derived. They are the volumes of the chambers $R_2^{(c)}$.

### 6.2 Derivatives on the input letters (task 1)

- **Multiplicative factor.** A holomorphic derivative $\partial_{+\dot a}$ on letter $X_r$ multiplies the numerator by
  $i k_{r,+\dot a}$, which is $i\bar q_{r,+\dot a}=i(\alpha_rp_1+\beta_rp_2)_{+\dot a}$ at the saddle. This is the
  abelian part; the $g[V_+,\cdot]$ completion of $D_+$ is a 4-letter word and is not part of this projection.
- **No fluctuation terms.** The numerator with $d$ derivatives is homogeneous of degree $4+d$. A pairing
  $\langle q_+q_-\rangle$ lowers the external degree by 2, so it cannot reach the $(2+a,2+b)$ structure, $a+b=d$.
  The saddle evaluation therefore stays exact with exponential sources $e^{\theta_r\cdot\partial}$.
- **Computed** (`deriv_check.py` → `out/deriv_check.json`):
  - at the holomorphic point, 96 rows (96 non-zero; fan all cuts, bubble cuts $L_0,L_4$ and $L_2$; words $\operatorname{tr}(\mathfrak f\mathfrak f\mathfrak f)$, $\operatorname{tr}(c\mathfrak f\mathfrak f)$, $\operatorname{tr}(\bar\phi\mathfrak f\Psi)$; patterns $(\partial_1,\cdot,\cdot)$, $(\cdot,\partial_2,\cdot)$, $(\partial_1\partial_2,\cdot,\cdot)$, $(\partial_1,\cdot,\partial_2)$): $W_d=W_0\prod(ik_{r,+})$ in all rows, exactly. Off the plane ($G_0$, fan, all 5 cuts, $\operatorname{tr}(\mathfrak f\mathfrak f\mathfrak f)$, $d=1,2,2$): $W_d(2p)=2^{4+d}W_d(p)$ in all 15 rows.
- **Result.** With §6.1, for every word $X_0X_1X_2$ and any derivatives (or exponential sources) on the letters,

$$
s_2\big[X_0(z_0)X_1(z_1)X_2(z_2)\big]_{3\to2}^{G_0}=\Big(\frac N{16\pi^2}\Big)^2\sum_{E,E'}C_{EE'}\int_{R_2}d^2\alpha\,d^2\beta\;
(\epsilon\,\partial_+\otimes\partial_+)^2E(\zeta)E'(\zeta'),\qquad\zeta=\sum\alpha_rz_r,\ \zeta'=\sum\beta_rz_r,
$$

  with the same constants $C=24[Q_2]$ as at order 0. This is the fan formula (`eq:qn-matrix-chain`, published (2.10)).
  The bubble and quartic graphs contribute zero at every order (§6.4).
- **Examples.** At orders 1 and 2 the coefficients are $C$ times flat moments over $R_2$ (`out/fan_measure.json`).
  - Order 0: $\operatorname{tr}(\mathfrak f\mathfrak f\mathfrak f)\to c\,\mathfrak f$ has coefficient
    $g^3\langle1\rangle=g^3/24$ (units $(N/16\pi^2)^2\epsilon(b,c)^2$).
  - Order 1: $\operatorname{tr}(\partial_{+\dot a}\mathfrak f\,\mathfrak f\mathfrak f)\to c\,\mathfrak f$ has coefficient
    $g^3\big[\langle\alpha_0\rangle\,\partial^{(E)}_{+\dot a}+\langle\beta_0\rangle\,\partial^{(E')}_{+\dot a}\big]$, with
    $\langle\alpha_0\rangle=\frac1{48}$ and $\langle\beta_0\rangle=\frac1{144}$.
  - Order 2 on $X_1$: the moments are $\langle\alpha_1^2\rangle=\frac1{160}$,
    $\langle\alpha_1\beta_1\rangle=\frac1{180}$ and $\langle\beta_1^2\rangle=\frac1{160}$.

### 6.3 Superpotential couplings (task 2)

**Scan** (`scan.py ... --tag=ybar` → `out/scan_ybar_d*.json`; `assemble_ybar.py` → `results_ybar.json`): all 7
diagrams × {$G_0$, $G_{\rm split}$} × all cuts, with the manuscript vertex $\bar W=\frac{\bar y}3\operatorname{tr}\bar\phi^3$
on.

| word | output | $G_0$ total $24[Q_2]$ | Stage 24 |
|---|---|---|---|
| $\operatorname{tr}(\mathfrak f\mathfrak f\Psi)$ | $(c,\Psi)$, $(\Psi,c)$; $(\bar\phi,\bar\phi)$ | $g^3$, $g^3$; $\sqrt2\,i\,g^2\bar y$ | same |
| $\operatorname{tr}(\mathfrak f\Psi\Psi)$ | $(c,\bar\phi)$ / $(\bar\phi,c)$ | $i\,g^2\bar y$ / $-i\,g^2\bar y$ | same |
| $\operatorname{tr}(\Psi\Psi\Psi)$ | $(c,c)$ | $-\frac{\sqrt2}{2}\,i\,g^2\bar y$ | same |
| $\operatorname{tr}(\bar\phi\Psi\Psi)$ | — | 0 | 0 |

**Per topology.**
- *Fan.* $W_c/N_c$ is one constant, $\bar y$ parts included, for the 5 cuts and both gauges.
- *Bubbles.* $W_c=C\,B_c$, with the same $C$ as the fan and the universal bubble polynomial $B_c$ of §3
  (`sym_d1/2.json`), which vanishes identically at the saddle. So they integrate to 0.
- *Quartic.* Zero.
- *Gauges.* $G_0=G_{\rm split}$ pointwise.
- *Status.* These are single-point tests at the generic holomorphic point, plus one exact symbolic check. For the
  pure-$\bar y$ word $\operatorname{tr}(\Psi\Psi\Psi)$, bubble A, cuts $L_0$ and $L_4$:
  $N=\frac{\sqrt2}{2}ig^2\bar y\,(\kappa_1-1)\,\epsilon(q_{L_4},q_{L_1})$ and $-\frac{\sqrt2}{2}ig^2\bar y\,\kappa_2\,\epsilon(q_{L_4},q_{L_1})$.
  These are $C$ times the same $B_c$ as for $\operatorname{tr}(\mathfrak f\mathfrak f\mathfrak f)$, and $n(t)\equiv0$ exactly
  (`sym_d1.json`).

### 6.4 Proofs (task 4)

**(a) Bubble lemma.**
- *Kirchhoff part (proved, general).* Let lines $e,e'$ join the same two vertices, with external momenta on the
  holomorphic plane. Stationarity of $\sum_lt_lq_l^2$ under the loop momentum running around the cycle $e\bar e'$
  gives $t_e\bar q_e=t_{e'}\bar q_{e'}$ for all $t\ge0$, including a shorted cut line. Hence
  $\epsilon(\bar q_e,\bar q_{e'})=0$. If the bubble vertex $v$ is cubic with no external leg, its third line carries
  $\mp(\bar q_e+\bar q_{e'})$, so every $\epsilon$ of two momenta at $v$ vanishes. A shorted line can create such a
  bubble; this is why the $-K_0$ parts vanish in §6.1.
- *Numerator part: what is needed.* $N$ must contain a factor $\epsilon(q_a,q_b)$ with $a,b$ incident to $v$.
  - In the holomorphic theory this is **proved by form degree**. $P=\bar\partial^*\!\int K$ carries one $(0,1)$-form
    $\propto q_{+\dot a}\,d\bar z^{\dot a}$ at one of its two ends. The cut $K$ carries total degree 2. The operator
    (not integrated, 0-form letters) absorbs degree 0. Each cubic vertex (derivative-free $\mu$, $\bar W$ included)
    absorbs exactly 2. At two loops the supply $\#P+2=6$ equals the demand $2\cdot3$.
  - For a bubble at $\mathcal O$, both bubble lines must put their form at $v$. If neither is the cut, $v$ receives
    exactly these two, giving the factor $(q_e\cdot d\bar z)\wedge(q_{e'}\cdot d\bar z)=\epsilon(q_e,q_{e'})\,d^2\bar z$.
    If one is the cut, $v$ would receive $2+1>2$ and the graph is identically zero. This matches the engine: cuts on
    bubble lines vanish even at generic real momenta.
  - Input derivatives only multiply 0-form letters, and $\bar W$ is a derivative-free cubic vertex, so the argument
    covers **every derivative order and the superpotential**.
  - Consistency check: the same counting reproduces the fan numerators of `q2_fan`. For cut $k_0$, the cut puts degree
    2 at $v_0$; then $r_1$ must deposit at $v_1$ and $r_2$ at $v_2$, giving
    $N_{k_0}\propto\epsilon(k_1,r_1)\,\epsilon(k_2,r_2)$, exactly the Stage 24 formula.
  - In $G_0$ the numerator part is **computed, not proved**. The $G_0$ numerators equal the split-gauge ones
    pointwise on the plane (all diagrams, words, cuts at a generic point; exact polynomials for the bubble rows), and
    Stage 24 transfers $G_{\rm split}$ to the twisted numerators.
  - All 21 exact bubble polynomials (18 in $G_0$, 3 in $G_{\rm split}$) have the factor, and all $\bar y$ and
    derivative rows are proportional to them.

**(b) Quartic-vertex topologies (proved).**
- Under $x\to\lambda x$ with canonical field weights and weight $-\frac12$ for the twist ghost $\xi$, the action and the
  free matrices are homogeneous. Ghost number fixes the power of $\xi$ in an amplitude with given external letters,
  independently of the graph: $P$-contractions have ghost number 0 and the cut has $-1$.
- So the coefficient of a given output monomial has the same mass dimension for every graph. A graph with $n$ lines
  then has numerator degree $D_n=D_5-2(5-n)$. Since $D_5=4+d$ (computed: $W(2p)=2^{4+d}W(p)$), the 4-line (quartic)
  graphs have $D_4=2+d$.
- Gaussian pairings only lower the external degree, so a quartic graph has no component of external degree $4+d$.
  It contributes **nothing** to the $3\to2$ part, at any derivative order, in any gauge and for any colour.
- Observed on top of this: all four quartic topologies vanish identically on the plane, and diagram 3 also off it.

**(c) Per-cut values (derived).** See §6.1: the exact identity $U^{-2}N_c=t_c\prod t_k/U^4$, the exact Mathematica
integrals, and the chamber theorem for the sum $1/24$.

**(d) Subtractions and counterterms at any derivative order.** Proved for the fan; the bubbles and quartic graphs
vanish anyway.
- *No logarithm.* By §6.1, $I_c(\Lambda)$ is the integral of a bounded $f$ over an increasing family of regions of
  $R_2$, which has finite volume. So no $\log\Lambda$ appears and the limit is $L$-independent, for every $f$.
- *$-\hbar(s_1\mathcal O)_\varepsilon[L]$.* Its graphs in this projection are the leading terms
  $F^{(0)}_\gamma=\lim\lambda^{n_o}F(u_\gamma,\lambda u_o)$ of the two-loop diagrams, with the cut loop
  $\gamma\ni\mathcal O$ shrunk.
  - If $\gamma$ leaves two outer lines, then in $\Gamma/\gamma$ they join the shrunk vertex to the same far vertex
    $v$, which is a bubble. If $\gamma$ leaves one outer line, as for the big cycle, that line becomes a self-loop of
    $\Gamma/\gamma$ with zero saddle current, and $N_c$ contains it in an $\epsilon$; for example
    $\epsilon(k_0,k_1)\in N_{r_1}$.
  - The far vertex has one spoke, one chain line and one external letter. By form degree its factor is
    $\epsilon$(spoke, chain), and this factor is in $N_c$ for every cut inside $\gamma$. For example
    $\epsilon(k_2,r_2)\in N_{k_0}$ for $\gamma=\{k_0,r_1,k_1\}$, and $\epsilon(k_0,-p_1)\in N_{k_1}$ for
    $\gamma=\{k_1,r_2,k_2\}$, where all three momenta at $a_0$ are parallel.
  - The factor vanishes at the reduced saddle, so $F^{(0)}_\gamma=0$. A bounded derivative factor does not change
    this, so **every subtraction graph vanishes at every derivative order**. The proper-time power counting
    $\omega_S+|S|=-1$ on the outer sets (§4) is the same fact.
- *$-(s_0\mathcal O)_\varepsilon[L]$ and the one-loop counterterms.* As in §4.6–4.7: graph-by-graph cancellation and
  purely singular coefficients in the minimal scheme. Nothing there depends on the derivative order.

### 6.5 General colour (task 3)

**Colour factorization.** Every cubic vertex of the manuscript action has a colour tensor fixed by the multiplet types
of its legs: $f$ (vector³), $t$ (vector–chiral²), $\bar W$ (chiral³). Propagators are colour-diagonal.
- For the fan, the types of the two chain lines are forced by the letters and the outputs: at $v_0$ and $v_2$ two
  legs are known, and only vvv, vcc and ccc vertices exist.
- So each (letter order $\sigma$ along the chain, $E$, $E'$) has one colour-stripped kinematic constant, the planar
  $C(\text{word}_\sigma;E,E')$, and the full-colour amplitude is $\sum_\sigma\sum_{EE'}C\times$(contraction of
  $f,t,\bar W$ and the operator tensor) $\times\frac1{24}$.
- This is exactly the general-tensor fan chain $B_2$, because $C=(SMSMS)_{EE'}$ for all 64 words (Stage 24).
  `stage31/q2general/planar_check.json` reproduces these from general tensors to $3\cdot10^{-15}$.
- The heat-kernel-specific inputs are the constants $C$ (checked in $G_0$ for the words above) and the vanishing of
  bubbles and quartic graphs, which does not depend on colour.

**Direct test of non-planar colour flows in $G_0$** (`np_check.py` → `out/np_check.json`).
- Setup: the 6 letter orders of the fan × the 8 cyclic orders at its cubic vertices give 48 ribbon embeddings. Of
  these, 26 have a single-trace output: 2 of genus 0 and 24 of genus 1, i.e. non-planar. The other 22 are
  double-trace and were skipped. Every face gets its own colour index, and the engine runs at the holomorphic point.
- Prediction: $W=\big(\prod_vw_v\big)\,C(\text{word}_\sigma)\,N_c^\sigma$, where $N_c^\sigma$ is the fan numerator of
  the graph in its own labels. The vertex weight is $w_v=1$ for the reference orientation and $\sigma_v$ for the
  reversed one, with $\sigma=-1$ for $f/t$-type and $+1$ for $\bar W$-type. A vertex whose three corners lie on
  one face has $w_v=1+\sigma_v$.
- **Result** (`np_analyze.py` → `out/np_analyze.json`): 182 output rows from 52 computed (embedding, word) configurations (48 genus 1 and 4 genus 0, i.e. 26 embeddings × 2 words; the 22 embeddings in which an external leg has the same face on both sides are double-trace structures and were skipped), words $\operatorname{tr}(\mathfrak f\mathfrak f\mathfrak f)$ and $\operatorname{tr}(\mathfrak f\mathfrak f\Psi)$ (with a $\bar W$ vertex), cut on the $X_0$ line: every engine value equals the prediction exactly. The complete rule needs two refinements of the first version in `np_check.py`. (i) The chain-line types are found by enumerating the valid vertex types; a $\bar W$ vertex is ccc, not vcc. (ii) A vertex whose three corners lie on one face carries both orientations, so it has weight $1+\sigma_v$: 0 for $f/t$ and 2 for $\bar W$. The engine gives exactly 0 on the 4 such $f/t$ configurations. The first rule's mismatches in `np_check.json` are errors of that shortcut, not of the engine. So in $G_0$ every non-planar (genus-1) colour flow of the fan is the planar colour-stripped constant times the $f/t/\bar W$ colour weight. The general-colour $Q_2$ is therefore the general-tensor chain, the planar letter constants contracted with $f$, $t$, $\bar W$ (q2general).

## Files

| file | role |
|---|---|
| `topologies.py` | enumeration of the two-loop graphs and of their planar embeddings (colours) |
| `graphs.py` | generic amplitude engine (any graph, any cut, $G_0$/$G_{\rm split}$/$G_H$), quartic vertices, momentum routing |
| `test_fan.py` | engine = `q2_fan.py` on the fan, amplitude by amplitude |
| `cme_quartic.py` → `out/cme_quartic.json` | classical master equation at quartic order (normalization of $S_4$) |
| `scan.py`, `analyze_scan.py` → `out/scan_d*.json`, `out/scan_summary.json` | all diagrams, words, gauges, cuts at a generic holomorphic point |
| `scan_generic.py`, `degree_summary.py` → `out/generic_d*.json`, `out/degree_summary.json` | momentum degree 4 off the plane |
| `symnum.py` → `out/sym_d*.json` | exact numerators as polynomials in the loop coordinates |
| `integ.py` | routing, Kirchhoff saddle, quadrature nodes |
| `cutint.py` | the cut integral $I(\Lambda)$ (projective form, 24 ordered sectors, tanh-sinh) |
| `fan_ref.py`, `fan_ref_common.py`, `fan_ref_sd.py` → `out/fan_ref_n*.log` (first integrator), `out/fan_ref_sd.log` (sector-decomposed, n = 16, 20, 30, 40) | normalization: $\sum_c I_c=1/24$ |
| `powercount_fan.py` → `out/powercount_fan.json` | proper-time power counting of the fan |
| `integrate_diag.py` → `out/int_d*.json` | saddle substitution, power counting, integrals of the exact numerators |
| `assemble.py` → `results.json` | totals, per-topology table, comparison with Stage 24 and Stage 26 |
| `fan_measure.py` → `out/fan_measure.json` | identity $U^{-2}N_c=t_c\prod t_k/U^4$; exact $R_2$ moments vs heat-kernel moments (§6.1) |
| `exact/fan_exact.wl` (Mathematica) | exact per-cut fan integrals and their sum $1/24$ (§6.1) |
| `deriv_check.py` → `out/deriv_check.json` | derivative letters: multiplicative factor at the point; degree $4+d$ off the plane (§6.2) |
| `scan.py --tag=ybar`, `assemble_ybar.py` → `out/scan_ybar_d*.json`, `results_ybar.json` | superpotential words (§6.3) |
| `np_check.py` → `out/np_check.json` | non-planar colour flows of the fan in $G_0$ (§6.5) |
| `np_analyze.py` → `out/np_analyze.json` | complete colour-weight rule applied to the `np_check` data (§6.5) |
| `assemble_ext.py` → `results.json` ("extension") | merges the extension results |
| `queue.sh`, `waitfor.sh`, `prof_setup.py` | run helpers |

Memory: one engine process peaks at about 0.3 GB numerically and 1.3–2.5 GB symbolically. At most two heavy
processes ran at once. A guard stopped symbolic runs above 2.5 GB (fan) or 2.2 GB (bubble queue); only the symbolic
fan cut $L_2$ was stopped. While that run was near its guard, a 0.7 GB degree-check job was also running, so the total
briefly reached about 3.2 GB, slightly over the 3 GB cap.

```bash
cd stage31/twoloop
python3 cme_quartic.py
python3 test_fan.py b,b,b GS
python3 scan.py 0,1,2,3 "b,b,b;c,b,b;g,b,be;g,g,b;c,g,be" G0,GS
python3 scan.py 4,5,6   "b,b,b;c,b,b;g,b,be;g,g,b;c,g,be" G0,GS
python3 analyze_scan.py
python3 scan_generic.py 0,1,2 "b,b,b;g,b,be" G0; python3 degree_summary.py
python3 symnum.py 1 "b,b,b;c,b,b;g,b,be" G0 L0,L3,L4
python3 symnum.py 2 "b,b,b;c,b,b;g,b,be" G0 L2,L3,L4
python3 fan_ref_sd.py 40; python3 powercount_fan.py
python3 integrate_diag.py 0 30,40
python3 assemble.py
```
