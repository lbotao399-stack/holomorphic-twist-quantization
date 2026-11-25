# The N=4 engine: three adjoint chiral multiplets with $W=\operatorname{tr}\Phi_1[\Phi_2,\Phi_3]$

N=4 super-Yang–Mills in N=1 language, twisted at $\xi_0$, in the BV form of Stage 12: the vector multiplet, three adjoint chiral multiplets, and the superpotentials
$$W=y\operatorname{tr}\Phi_1[\Phi_2,\Phi_3],\qquad \bar W=\bar y\operatorname{tr}\bar\Phi_1[\bar\Phi_2,\bar\Phi_3].$$
Per momentum mode there are $12+3\times8$ fields and their antifields, 72 coordinates. Gauge $\Psi=\operatorname{tr}c'(\partial\cdot V+iD)$; split gauge $G_{\rm split}=\iota\bar\partial^*p+q^2h'$ for the graphs, as in Stages 17–20.

> **Stage 22 correction.** These are historical cubic-engine checks. The revised monograph states the representation, quartic/source and homotopy-identification hypotheses explicitly; see [Stage 22](../stage22/README.md).

## 1. The engine (`phys.py`)

A copy of `stage12/phys.py` with three flavour blocks (`chiral1..3`). Everything is solved from the cubic master equation $\{S_2,S_3\}=0$:

- **Gauge and gauge–matter couplings.** As in Stage 12, flavour symmetric. The gauge–matter structures are summed over flavours, and the solution space is one-dimensional.
- **Superpotentials.** The candidates are the twelve structures $\operatorname{tr}(F_a\phi_b\phi_c)$ and $\epsilon^{\alpha\beta}\operatorname{tr}(\phi_a\psi_{b\alpha}\psi_{c\beta})$, one per ordered triple of distinct flavours. The master equation leaves a 2-dimensional space of solutions, one per cyclic word $\operatorname{tr}\phi_1\phi_2\phi_3$, $\operatorname{tr}\phi_1\phi_3\phi_2$. The engine takes the combination whose F-terms are $\epsilon_{abc}\operatorname{tr}(F_a\phi_b\phi_c)$, i.e. $F_a\,\partial W/\partial\phi_a$ for $W=\operatorname{tr}\phi_1[\phi_2,\phi_3]$. The Yukawa terms then come out as $\epsilon_{abc}\,\epsilon^{\alpha\beta}\operatorname{tr}(\phi_a\psi_{b\alpha}\psi_{c\beta})$, all coefficients $\pm1$.
- **Free couplings.** $y,\bar y$ are free. Neither the cubic nor the quartic master equation for the manifest N=1 algebra fixes the enhanced N=4 relation between these couplings and the gauge coupling. That relation follows from the additional supersymmetry transformations. The historical checks were run at $y=\bar y=1$; this alone is not a proof for every coupling. Stage 22 keeps formal coupling markers in its stated cubic identities.

`common3.py` makes the Stage 12/17 machinery (numerical modes, projectors, line operators) run on this engine.

## 2. Structural facts (`facts3.py`, `facts3.json`)

| fact | one flavour (Stage 18/20) | N=4 content |
|---|---|---|
| cubic master equation | holds | holds |
| vertex terms (W, $\bar W$ on) | 477 | 975 (54 from $W$, 54 from $\bar W$) |
| charge $\chi=\sum_f(\#\phi_f+\#\psi_{2f}-\#\phi_f^+-\#\psi_{2f}^+)$ of the vertex terms | 0, 1, 2 | 0, 1, 2; every $W$ term 2, every $\bar W$ term 0 |
| $\chi=0$ terms with a charged field | $\phi^+[\phi,c]$, $\psi_2^+[\psi_2,c]$ | the same, per flavour |
| split-gauge lines: non-neutral / flavour-changing pairs | 0 / – | 0 / 0 (93 joined pairs) |
| heat kernel | neutral | neutral, flavour-diagonal (72 pairs) |
| standard gauge $G_0$ | not neutral | not neutral: $\phi_f$–$\bar\phi_f$, $\psi_{2f}$–$\bar\psi_f$; flavour-diagonal |
| projector on charged coordinates | $\phi,\psi_2,\psi_2^+\mapsto0$, $\phi^+\mapsto\bar\psi$ | the same, per flavour |
| (T) terms with two contact-type legs | 0 | 0; the contact pairs are flavour-diagonal |
| (3) $I(\Pi,\Pi,1-\Pi)\neq0$ | only $\bar W$ terms | only $\bar W$ terms: $\bar F_a\bar\phi_b\bar\phi_c$, $\psi_{1a}^+\bar\phi_b\bar\phi_c$ |
| (B1) holomorphic terms | exactly one B-type leg, or $\bar W$ ($\gamma\gamma\gamma$) | the same: AAB, ABA, BAA 255 each; AAA 72 ($\bar W$) |
| (B2) with $W$ off | holds | holds |
| (B2) with $W$ on | fails only through $\phi\psi_1\psi_2$ | fails only through $\phi_a\psi_{1b}\psi_{2c}$ |

These checks supply component evidence for the conditional graph theorems. Their unrestricted-momentum, representation, quartic and source scope must be checked separately. Stage 22 upgrades specified cubic identities to exact symbolic polynomials; the full enhanced-supersymmetry physical existence theorem is independent of this census.

## 3. Graphs

**$Q_1$ on all 64 ordered pairs of letters** (`graphs3.py`, `graphs3.json`, `graphs3_more.json`). Letters $c,b,\gamma_f=\bar\phi_f,\beta_f=\psi_{1f}$, $f=1,2,3$. The heat kernel sits on any of the three lines; external legs are letters; derivative patterns on $Y$ are none, $\partial_1$, $\partial_2$, $\partial_1^2$. The four computations:

- hol: the holomorphic theory with $\bar W$;
- the original theory in the split gauge with $W$ and $\bar W$ on;
- the same with $W$ off;
- the same with $W$ on and every vertex term containing $\phi_f,\psi_{2f},\phi_f^+,\psi_{2f}^+$ deleted.

They agree exactly for every pair and pattern: all 256 cases (64 pairs × 4 patterns), rational part and $\log\tfrac32$ part both compared. 27 of the 64 pairs are non-zero, and they include the $\bar W$-dependent outputs:

- $\beta_a\beta_b\to c\,\gamma_c$ ($a,b,c$ distinct);
- $b\,\beta_a\to\gamma_b\gamma_c$;
- $b\,b\to\beta_f\gamma_f+\gamma_f\beta_f$ (each flavour), and $b\,c$.

The Konishi pairs $\beta_f\gamma_f\to c\,c$ give the one-flavour value for each flavour, so $\sum_f\operatorname{tr}\psi_f\bar\phi_f$ has three times the one-flavour anomaly.

**$W$ loops with every external leg free** (`w_loops3.py`, `w_loops3.json`). These are the graphs that could produce $W$-dependent counterterms or master-equation corrections at one loop:

- bubbles with one or two $W$ vertices, both lines split-gauge or one heat-kernel line: identically zero;
- triangles with one $W$ vertex and two full vertices, all lines split-gauge or the heat kernel on any one line: identically zero.

Control (`w_loops3_control.py`): the same triangle with the BRST vertex $\bar\phi_1^+[\bar\phi_1,c]$ in place of $W$ gives 17 non-zero terms (heat kernel on a line), so the zeros are not an artefact of the contraction code. At one loop, then, there are no $W$-dependent local terms at all in the split gauge. Beyond one loop the charge argument (Stage 20 note) applies; its inputs are the facts of §2.

## 4. Not done

- **Quartic vertices.** These are the F-term potential $|\partial W|^2$ (absent here, since $F$ is kept), the D-term and the seagulls. They are not in the engine; their charges ($\chi\ge0$) are read off the action.
- **The N=4 value of $y$.** Not imposed, since nothing above depends on it.
- **Two loops.** No two-loop graph in the N=4 content was evaluated.

