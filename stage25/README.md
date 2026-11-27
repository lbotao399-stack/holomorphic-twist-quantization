# Stage 25: composite operators in BMHV dimensional regularization — $\delta\mathcal O$, the action principle, $s_1(f_{++}\bar\lambda)$, $s_1(f_{++}f_{++})$

Goal: in DR with the BMHV $\gamma_5$ scheme alone (no heat kernel), define the counterterm $\delta\mathcal O$ of a composite operator and its Ward variation. Then derive $s_1(f_{++}^A\bar\lambda_{\dot a}{}^B)$ and $s_1(f_{++}^Af_{++}^B)$ for $s=s_{\rm BRST}+Q_-$ in pure $\mathcal N=1$ SYM. Compare the result with the heat-kernel two-site density of Stage 24.

The write-up is a drop-in subsection for §2.2 of the article (*Worked showcase: pure N=1 SYM in BMHV*): [`report/dr_composite.tex`](report/dr_composite.tex), with its tables `report/tab_*.tex`. A standalone build is [`report/dr_composite_standalone.pdf`](report/dr_composite_standalone.pdf); its references to the rest of the article show as `??`. To use it in the article, put `\input{dr_composite.tex}` after the "Two lessons" list, before `\subsection{Pedagogical introduction to Costello's BV formalism ...}`, and copy the four `.tex` files next to `sec2_primer.tex`.

## 1. Answers to the two questions

**Can one simply take "$++$"?** Yes, if the component is taken by contraction with constant four-dimensional spinors $\zeta=\zeta_4\otimes s_0$ (Lemma `lem:bmhv-pp`). $\hat C\Gamma^m$ and $\hat C\Gamma^{[m}\Gamma^{n]}$ are antisymmetric, so the rank-1 and rank-2 hat bilinears between commuting constants vanish. Therefore:
- $f_{++}^{(d)}=\bar f_{++}$ is built from $F_{\mu\nu}$, $\mu,\nu\le3$;
- $s_d\bar\lambda_{\dot a}=s_4\bar\lambda_{\dot a}$ exactly, so $E_{\bar\lambda}=0$;
- the letter $\mathfrak f$ fails to close only by the hat part of the $\lambda_-$ EOM, $E_{\mathfrak f}=-\Gamma^m\hat\nabla_m\lambda_+$.

A field-valued projection would leave a hat index open. It differs from this one by an evanescent operator, which is a finite redefinition $\delta\mathcal O_{\rm fin}$.

**Do the counterterms of $\mathcal O$ and $s\mathcal O$ match?** At the $1/\varepsilon$ level they match, as forced: $\delta P_{\rm sing}=s_4\delta\mathcal O_{\rm sing}+(S^{\rm sing}_{\rm ct},\mathcal O)$. None of the 716 computed output components has a pole. At the finite level they do not match, and the mismatch is $s_1$ (Theorem `thm:bmhv-s1`):
$$
\hbar\,s_1\mathcal O=\mathrm{LIM}\big\{[E_{\mathcal O}]\cdot\Gamma^{(1)}+[\Delta_0\otimes\mathcal O]\cdot\Gamma^{(1)}\big\}+(\delta S_{\rm fin},\mathcal O)+s_4\delta\mathcal O_{\rm fin}-\delta P_{\rm fin},
$$
with $E_{\mathcal O}=(S_d,\mathcal O_d)|_{\varphi^\ddagger=0}-P_d$ (the operator's evanescent closure) and $\Delta_0=\tfrac12(S_d,S_d)|_{\varphi^\ddagger=0}$ (the action's Fierz breaking). The restoring counterterm $\delta S_{\rm recover\ susy}$ does not remove the second piece. The renormalization degrees of freedom are $\delta\mathcal O_{\rm fin}$, $\delta P_{\rm fin}$, $\delta S_{\rm fin}$ (only $b-a$ is fixed), the evanescent continuation and the gauge. On an $s_4$-closed operator they shift $s_1$ by $s_4$-exact terms.

## 2. Results (one loop, order $g^2$, Feynman gauge; units $g^2N/16\pi^2$ per face; $b=p_{1+}$, $c=p_{2+}$, $\varepsilon(b,c)=b_1c_2-b_2c_1$)

| pair | $s_1$ class (letters at sites 1, 2) | mechanisms |
|---|---|---|
| $\mathfrak f\mathfrak f$ | $\frac{i}{2}\varepsilon(b,c)\,(\mathfrak f(p_1)c(p_2)-c(p_1)\mathfrak f(p_2))$ | $E$ only ($\Delta_0\otimes\mathfrak f\mathfrak f$ starts at $g^3$) |
| $\mathfrak f\bar\lambda_{\dot a}$ | $\frac1{12}(b_{\dot a}+2c_{\dot a})\,\varepsilon(b,c)\,c\,c$ | $E$: $(2b+5c)/24$; $\Delta_0$: $-c/24$ |
| $\bar\lambda_{\dot a}\mathfrak f$ | $\frac1{12}(2b_{\dot a}+c_{\dot a})\,\varepsilon(b,c)\,c\,c$ | $E$: $(5b+2c)/24$; $\Delta_0$: $-b/24$ |
| $\mathfrak f\,\partial_{+\dot a}c$ | $\frac16(b_{\dot a}+2c_{\dot a})\,\varepsilon(b,c)\,c\,c$ | $O(\xi)$ and $O(\xi^2)$ mixing: equal halves |
| $\partial_{+\dot a}c\,\mathfrak f$ | $\frac16(2b_{\dot a}+c_{\dot a})\,\varepsilon(b,c)\,c\,c$ | same |
| $\mathfrak f c$, $c\,\mathfrak f$ | $-\frac{i}{2}\varepsilon(b,c)\,c\,c$ | same |

All eleven classes equal the heat-kernel two-site density exactly (`letter_check.json`, DR/HK $=1$). In covariant form:
$$
s_1\operatorname{tr}(\cdots\mathfrak f\mathfrak f\cdots)=i\tfrac{g^2N}{16\pi^2}\big[\varepsilon^{\dot a\dot b}\operatorname{tr}(\bar\lambda_{\dot a}\nabla_{+\dot b}\mathfrak f)-\varepsilon^{\dot a\dot b}\operatorname{tr}(\nabla_{+\dot a}\mathfrak f\,\bar\lambda_{\dot b})\big],
$$
$$
s_1\operatorname{tr}(\cdots\mathfrak f\bar\lambda_{\dot a}\cdots)=i\tfrac{g^2N}{16\pi^2}\big[\tfrac13\varepsilon^{\dot b\dot c}\operatorname{tr}(\nabla_{+\dot b}\bar\lambda_{\dot a}\bar\lambda_{\dot c})+\tfrac23\varepsilon^{\dot b\dot c}\operatorname{tr}(\bar\lambda_{\dot b}\nabla_{+\dot c}\bar\lambda_{\dot a})\big]\quad(\text{mod EOM}).
$$
One-site part: $s_1\mathfrak f^A=-i\frac{g^2}{16\pi^2}F_{Axy}F_{Cxy}\varepsilon^{\dot a\dot b}\partial_{+\dot a}\bar\lambda_{\dot b}{}^C$. This is the $\lambda_-$ EOM, so it is $s_0$-exact.

Counterterm poles (units $g^k/16\pi^2\varepsilon$):
- each $f_{++}$ letter: $-\frac32F_{Axy}F_{Cxy}f_{++}^C$ ($=+3N f_{++}^A$ for $\mathfrak{su}(N)$);
- two-site parts: gauge-variant BPS-sector mixings with BRST-exact and EOM operators;
- $f_{++}\bar\lambda$ at order $g$: $\frac i6F^{ABC}p_{+\dot a}\varepsilon(p_+,\bar\lambda^C)$, which is $\partial_{+\dot a}$ of the $\bar\lambda$ EOM.

**Refinement of Stage 24 §2b.** Stage 24 states that no local redefinition lowers the letter number. The order-$g$ counterterm above is a letter-lowering mixing ($2\to1$), but it is an EOM operator ($s_0$-exact through $\bar\lambda^\ddagger$). So it shifts $s_1$ only by an exact term, and the two-site density of these pairs stays fixed, as the HK comparison confirms.

## 3. Method and engine

- **Spinors.** $\mathbb C^4\otimes S_{\widehat{}}$, with $\hat\gamma^m=\gamma_5\otimes\Gamma^m$, $C_d=C\otimes\hat C$, $\hat C^T=\hat C$. The four-dimensional $C,\gamma^\mu$ are fixed by the two-component action (`conventions.py`, all checks `True`).
- **Hat factor.** Every Clifford word, open chain or closed trace, is reduced to its metric ($SO(n)$-invariant) part by the normalized-trace matching formula $\sum_\tau\operatorname{sign}(\tau)\,s^k\,n^{\#\rm cycles}$. Cycles may run through several chains. Antisymmetric $\hat\gamma^{[\dots]}$ remainders between four-dimensional spinors are evanescent and dropped.
- **Lesson.** An earlier rule dropped cross-chain metric cycles as "evanescent". That gave wrong $f\bar\lambda$ classes. The correct LIM keeps the metric part.
- **UV parts.** Taylor expansion in external momenta; $d$-dimensional isotropic average of $(\bar k,\hat k)$; $R(n)/(16\pi^2\varepsilon)$ with $n=d-4$. Finite local part $=-2R_1/16\pi^2$.
- **Grassmann and colour.** Grassmann signs per contraction. Colour by union-find; the planar map is read from $\sum T^{AB}{}_{CD}t_At_B$ on $\mathfrak{gl}(3)$ and $\mathfrak{gl}(4)$.
- **Class.** Read on the BPS sector: $\bar\lambda_{\dot a}(p)=u\,p_{+\dot a}$ on shell, $V_{+\dot a}$ only through $f_{++}$ (checked), and $c(p)\leftrightarrow-2iu$ from $sV_{+\dot a}=\partial_{+\dot a}c-2\bar\lambda_{\dot a}$.
- **Ghost letters.** Their Feynman-gauge $O(\xi)$ mixing $\bar c\,\partial_M(i\Xi^TC_d\gamma_M\Lambda)$ enters at $O(\xi^2)$ and supplies half of the class.
- **Sign.** $\Delta_0$ is odd and is inserted first; for odd $\mathcal O$ this flips the sign of the double insertion.

**Validation** (`results.json`, `report/tab_validation.tex`):

| check | result |
|---|---|
| gaugino pole / tree | 1 |
| gluon pole | transverse, coefficient 1 |
| ghost pole / tree | $-\frac12$ |
| $\Delta_0$ breaking in $V\lambda$ | $X=\frac23$, i.e. $b-a=c_2/24\pi^2$ as in the article |
| $\Delta_0$ pole | 0 |
| $\lambda^3$ breaking channel | 0 |
| evanescent-insertion poles | all 716 output components finite |

## 4. Files and how to run

| file | role |
|---|---|
| `conventions.py` | four-component $C,\gamma^\mu,\gamma_5,\Xi$ from the manuscript $\sigma$ matrices, with checks |
| `bmhv.py` | engine: hat-word evaluation, Taylor/UV extraction, ring of one-loop graphs, colour union-find |
| `model.py` | vertices of $S_d$ ($\Lambda\Lambda V$, $VVV$, ghost), $E_{\mathfrak f}$, $f_{++}$ (linear + nonlinear), $\Delta_0$, the $O(\xi)$ mixing, letters |
| `run_s1.py [--xi2] [ops]` | $[E_{\mathcal O}]\cdot\Gamma^{(1)}$ and $[\Delta_0\otimes\mathcal O]\cdot\Gamma^{(1)}$ for each operator and channel → `out/s1_<op>_<ch>.json` |
| `run_ct.py [ops]` | poles of $[\mathcal O]\cdot\Gamma^{(1)}$ → `out/ct_<op>_<ch>.json` |
| `analyze.py`, `analyze_ct.py` | BPS-sector reduction, planar colour, gauge invariance through $f_{++}$ |
| `compare.py` | library: DR site density and the heat-kernel cell integral (from `stage24/q1_formula.py`, `q1_density.json`) |
| `letter_check.py` | DR versus HK for all eleven pairs → `letter_check.json` |
| `summary.py` | recomputes the engine checks; writes `results.json` and `report/tab_*.tex` |
| `test_selfenergy.py`, `test_ghost.py`, `test_restore.py`, `test_restore3.py` | engine checks of the validation table |

```bash
cd stage25
python3 run_s1.py --xi2          # all operators, O(xi) and O(xi^2); a few minutes
python3 run_ct.py
python3 letter_check.py
python3 summary.py
cd report && latexmk -pdf dr_composite_standalone.tex
```

## 5. Not computed

- The $g^3$ terms: their covariant completion follows from exact BRST invariance in BMHV, and the three-letter terms are letter-raising.
- The antifield-dependent part of $s_1$, which is not needed for the class.
- The matter sector. The article's $\bar\phi\,\hat\psi_+$ example needs the chiral multiplet in `model.py`.
- Two loops.
