# The Konishi graphs: $Q_1\operatorname{tr}(\psi_+D_{+(\dot a}D_{+\dot b)}\bar\phi)$ and $Q_1\operatorname{tr}(\psi_+\bar\phi)$, graph by graph

Original theory, split gauge, engine of Stage 12. Page: [q1-diagrams.html](q1-diagrams.html) (published artifact, version 3).

## 1. The graphs (FeynArts)

`feynarts/KonishiBV.mod` lists the split-gauge line kinds and BRST vertices that the engine finds for these fields (heat-kernel lines $\psi_1$–$\psi_1^+$, $\bar F^+$–$\bar F$, $\bar\psi^+$–$\bar\psi$, $\bar\phi^+$–$\bar\phi$; propagators $\psi$–$\bar\psi$, $\bar F^+$–$\bar\psi$, $\bar\psi^+$–$\bar\phi$; vertices $X^+[X,c]$). `feynarts/konishi_feynarts.wl`: `CreateTopologies[1, 1 -> 2]` gives one topology (the triangle); `InsertFields` for $\mathcal O\to c\,c$ gives 8 class insertions, all with exactly one heat-kernel line: the four graphs A1, A2, B, C, each for both orderings of the outgoing ghosts. `feynarts/konishi_draw.wl` paints them and restyles (STIX fonts, field names at both ends of each line, operator square, vertex names, momenta): `konishi_{A1,A2,B,C}.{pdf,svg,png}`, `konishi_four.*`. `KonishiExcluded.mod` is only for drawing the two excluded graphs, `excluded_A_contraction.*`, `excluded_box.*`. Run with `/Applications/Wolfram.app/Contents/MacOS/wolframscript -file …` (Wolfram 15, FeynArts 3.12).

| graph | $I_1$ | $I_2$ | marked line | other lines |
|---|---|---|---|---|
| A1 | $\psi_1^+[\psi_1,c]$ | $\bar\psi^+[\bar\psi,c]$ | $e_1$: $\psi_1$–$\psi_1^+$ | $e_2$: $\psi_1$–$\bar\psi$, $e_3$: $\bar\psi^+$–$\bar\phi$ |
| A2 | $\bar F^+[\bar F,c]$ | $\bar\psi^+[\bar\psi,c]$ | $e_1$: $\bar F^+$–$\bar F$ | $e_2$: $\bar F^+$–$\bar\psi$, $e_3$: $\bar\psi^+$–$\bar\phi$ |
| B | $\bar\psi^+[\bar\psi,c]$ | $\bar\psi^+[\bar\psi,c]$ | $e_2$: $\bar\psi^+$–$\bar\psi$ | $e_1$: $\psi$–$\bar\psi$, $e_3$: $\bar\psi^+$–$\bar\phi$ |
| C | $\bar\psi^+[\bar\psi,c]$ | $\bar\phi^+[\bar\phi,c]$ | $e_3$: $\bar\phi$–$\bar\phi^+$ | $e_1$: $\psi$–$\bar\psi$, $e_2$: $\bar\psi^+$–$\bar\phi$ |

## 2. Amplitudes (`konishi_amplitudes.py`, `konishi_engine_noderiv.py`)

Fan notation of Stage 16 with $n=1$: currents $q_1=(1-\alpha)k+\beta k'$ ($\psi$ line), $q_3=\alpha k+(1-\beta)k'$ ($\bar\phi$ line), $q_2=-\alpha k+\beta k'$; Kirchhoff inverse $t_1=\tau/\beta$, $t_3=\tau/\alpha$, $t_2=\tau\mu/(\alpha\beta)$, $\mu=1-\alpha-\beta$, $U=\tau/(\alpha\beta)$; numerators $N_{e_1}=\alpha$, $N_{e_3}=\beta$, $N_{e_2}=\mu$ (times $\epsilon(k,k')$).

- **Measure, per graph (symbolic):** with the marked time fixed, $N_m\,dt\,dt/U^2=d\alpha\,d\beta$ exactly, for each $m$.
- **Region, per graph:** the engine's marked line is $e^{-\varepsilon k^2}-1$ (small time), so the marked line has the smallest Schwinger time, which is the smallest barycentric coordinate (checked at 400 points). Each graph is the flat integral over the triangle cut from the simplex by the centroid where its coordinate is smallest. In segment variables $x=\alpha$, $y=1-\beta$ ($0\le x\le y\le1$): $T_A$ on $x=0$ (A1, A2, half each), $T_C$ on $y=1$ (C), $T_B$ on the diagonal (B).
- **Check:** for all three components $\dot a\dot b$, the engine's class of every graph equals $-\tfrac12\epsilon(k,k')\times(\tfrac12$ for A1, A2$)\times\int_{T}(q_3)_{\dot a}(q_3)_{\dot b}$ exactly. Shares of $k^2,kk',k'^2$ in $\dot1\dot1$: $T_A$ $1/27,7/81,19/81$; $T_B$ $13/27,31/81,19/81$; $T_C$ $13/27,43/81,43/81$.
- **Konishi operator** $\operatorname{tr}\psi_+\bar\phi$ (engine, `konishi_engine_noderiv.json`): A1 = A2 = 1/6, B = C = 1/3 of the total; total $=2\kappa\,\epsilon^{\dot c\dot d}\operatorname{tr}\bar\lambda_{\dot c}\bar\lambda_{\dot d}$ = the holomorphic class.
- **Physical outputs per graph** ($\bar\lambda$ words, units $\kappa$) for $\operatorname{tr}\psi\bar\phi$ and the three derivative components: `konishi_amplitudes.json` (4); the four graphs sum to the Stage 15/16 $Q_1$ in every case.
- With the marked line at the top of the Schwinger range ($t_m=L$) the cells would be the kites of the largest coordinate; the per-graph split is regularization dependent, the sum is not.

## 3. Why only these graphs

- **$A_{+\dot a}$ from $D_{+\dot a}$ contracted:** no split-gauge line ends on $A_{+\dot a}$ ($\Pi A=0$, $G_{\rm split}A=0$, not a contact type); the heat kernel pairs it with $A^+$, which occurs only in $A^+[A,c]$, whose own $A$ has no line. Zero for every operator, every loop (fan checks with $A_a$ letters at $n=1,2$: zero). Non-zero in the standard gauge, where it changes the representative only.
- **Box with outgoing $A$:** with letter outputs the form-degree count needs $E=2V-3$ (box: $4\neq5$); an outgoing $A_{+\dot a}$ is not a cohomology field ($\Pi A=0$); the other chirality (1-form part of the $c$ multiplet) passes the count but is the $Q_0$-partner of $\bar\partial c$ and drops out of the class. The $[A,\cdot]$ parts of the output's covariant derivatives are fixed by covariance, not produced by graphs ($D\to\partial$ under $\iota^*_\infty$).
- **Others:** two-to-one graphs ($E=2\neq1$; numerators zero, also in the standard gauge); quartic vertices contain $A_{+\dot a}$; of 625 vertex-structure pairs only these four are non-zero; $W$ vertices by the charge $\chi$ ([N=4 note](N=4%20and%20the%20chiral%20superpotential.md)).

## 4. Not done

- The boxes with an unprojected external $A_{+\dot a}$ were not evaluated; the statements above are for external legs on cohomology fields (letters).
- The page's per-graph formula uses the engine's normalization ($-\tfrac12\epsilon(k,k')$ per unit area); the map to $\kappa$ units is through the Stage 16 table.
