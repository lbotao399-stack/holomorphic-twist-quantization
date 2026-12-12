# One differentiated curvature in the ghost pair

This is the one-loop, pure SYM, single-Majorana BMHV calculation needed on the right of
$s_0s'_1=-s'_1s_0$ for $(\partial_{+\dot b}\widetilde f_A)\widetilde f_B$.
Use the action, $s_0$ and $\widetilde f=f_{++}+2i\lambda^{\ddagger-}$ of
[Paper I, Sections 2–3](../../papers/I_dr_axiomatic/sections/s03_definitions.tex),
and the pair prescription of [Section 6](../../papers/I_dr_axiomatic/sections/s07_puresym.tex)
and [Section 7](../../papers/I_dr_axiomatic/sections/s08_allorders.tex) (labels
`s07:eq:O1` and `s08:eq:ghostpair`). We keep the latter pair term as printed, with
zero extra $g^3 V V\bar\lambda$ finite term. Set the FP ghost and all its derivatives to
zero **after** applying $s'_1$. The grading table `s07:eq:dims` gives degree two and
dimension three. The only outputs at zero FP ghost in the saturated sector are
$\partial_+\bar\lambda\,\bar\lambda$ and $V_+\bar\lambda\,\bar\lambda$.
There is no room for $\lambda^{\ddagger-}$ in this row. The pair contributes $g^k$
at $k$ external fields. This exhausts this projection at one loop.

## Result in Paper I conventions

With the open chain $[XYZ]=C^A{}_{XU}C_Y{}^{UW}C_{BZW}$ of `s07:eq:ffg3`,
and the two gauginos kept in the displayed order,

$$
\begin{aligned}
s'_1(c^A\partial_{+\dot b}\widetilde f_B)\big|_{c=0}
={}&\frac{g^2}{16\pi^2}C^A{}_{CG}\kappa^{GH}C_{BDH}
\left[\frac43(\partial_{+\dot b}\bar\lambda_{\dot a}{}^C)\bar\lambda^{\dot aD}
+\frac83\bar\lambda_{\dot a}{}^C\partial_{+\dot b}\bar\lambda^{\dot aD}
+4(\partial_{+\dot a}\bar\lambda^{\dot aC})\bar\lambda_{\dot b}{}^D\right]\\
&-\frac{g^3}{48\pi^2}\left[
(2[CDE]+[ECD]+2[CED])\bar\lambda_{\dot a}{}^C\bar\lambda^{\dot aD}V_{+\dot b}{}^E
+[CED]\bar\lambda_{\dot b}{}^C\bar\lambda_{\dot a}{}^D V_+{}^{\dot aE}\right].
\end{aligned}
$$

By translation invariance the row with the derivative on the ghost is
$\partial_{+\dot b}s'_1(c^A\widetilde f_B)-s'_1(c^A\partial_{+\dot b}\widetilde f_B)$.
In particular the cubic term flips sign. The finite term for $(\partial c)\widetilde f$
is fixed by this same Leibniz identity on $\delta_1$.

## Which graphs contribute

The insertion in the operator cut is $-c^A\partial_{+\dot b}\mathfrak E_\sharp(\widetilde f_B)$,
with the minus from passing the odd ghost. For the bulk cut use the ordinary input and
$\Delta_{\rm SUSY}$. As in `stage36/ch3_2_3_5/run_deriv.py` the sign in `run_family` for this odd input is $-1$.
Both cuts need one $S_{\lambda c'}$ on the ghost path. The $\xi^2$ closure defects contain
a source antifield with no propagator, and their ghost path cannot close in these external fields.
The restoring action counterterm contributes zero here as in Paper I, `s07:eq:raw`.
The nonlinear curvature and nonlinear lift defect are included. Each derivative on a two-field
slot is the sum of derivatives on the two factors.

In the tables a row is a nonzero stored Wick sum with fixed ordered vertex sequence, component
choices and attachment positions. The ring counts both orientations with a factor $1/2$.
The $g^2$ entries for the two differentiated words and their undifferentiated control consist
of 16 operator and 16 bulk rows each, from [Stage 36](../../stage36/ch3_2_3_5/out/deriv_offshell.json).
For each component of $c\,\partial\widetilde f$ at $g^3$ the census is

| Cut | Other vertices in addition to $S_{\lambda c'}$ and the insertion | Ring | Rows |
|---|---|---|---:|
| Operator | Three gaugino–gluon | Pentagon | 32 |
| Operator | Two gaugino–gluon, one three-gluon | Pentagon | 24 |
| Operator | Two gaugino–gluon, one ghost–gluon | Pentagon | 16 |
| Bulk | $\Delta_{\rm SUSY}$ and two gaugino–gluon | Pentagon | 32 |
| Bulk | $\Delta_{\rm SUSY}$, gaugino–gluon, three-gluon | Pentagon | 32 |
| Bulk | $\Delta_{\rm SUSY}$, gaugino–gluon, ghost–gluon | Pentagon | 16 |
| Bulk | $\Delta_{\rm SUSY}$ and gaugino–gluon, nonlinear $f_{++}$ at insertion | Box | 32 |

All pole coefficients vanish. In each of the six ordered chain colours the bulk finite terms
sum to zero. The quartic gluon vertex is included in the enumeration and gives no surviving row.

## Convention and amplitude check

The [Stage 25 engine](../../stage25/model.py) has $R_d V=+\nabla c+i\Xi^T C\gamma\Lambda$.
Identify $\bar\lambda=-Q_- V_+/2$ as in [Stage 36](../../stage36/ch3_2_3_5/ops36.py).
Then the engine ghost is minus the ghost of Paper I, whose $s_0 V_+$ contains $-\nabla_+c$.
The engine curvature insertion equals $(i/2)\widetilde f$ in its intrinsic field convention.
Thus on the ghost-free outputs of $c\,\partial\widetilde f$ the conversion from the stored rows is
$1/(-i/2)=2i$. This also follows by dividing by the no-derivative control from `s07:eq:raw`.

For clarity, in the following amplitude display $X,Y$ are the commuting spinor polarizations of
the two **ordered** external gauginos of colours $C,D$, $V$ is the gluon of colour $E$, and
$X\wedge Y=X_0Y_1-X_1Y_0$ in the reader's component order. With the common $g^2/(16\pi^2)$
removed, the engine's colour $C^A{}_{CG}\kappa^{GH}C_{BDH}$ gives

$$
\begin{aligned}
c\widetilde f &: -i(X\wedge Y),\\
c\partial_{+\dot b}\widetilde f &: -i(X\wedge Y)\,i(p_{0,+\dot b}+2p_{1,+\dot b})/3,\\
(\partial_{+\dot b}c)\widetilde f &: -i(X\wedge Y)\,i(2p_{0,+\dot b}+p_{1,+\dot b})/3 .
\end{aligned}
$$

After conversion, $\partial=ip$ gives the raw coefficients $2/3,4/3,0$ in the first line
of the result. At $c=0$ every term of $\delta_1s_0(c\,\partial\widetilde f)$ retains a ghost
or ghost derivative. On the term of `s08:eq:ghostpair` one obtains

$$
\begin{aligned}
s_0\delta_1(c^A\partial_{+\dot b}\widetilde f_B)\big|_{c=0}
&=-\frac{g^2}{48\pi^2}C^A{}_{CG}\kappa^{GH}C_{BDH}
\left[-2(\partial_{+\dot b}\bar\lambda_{\dot a}{}^C)\bar\lambda^{\dot aD}
-4\bar\lambda_{\dot a}{}^C\partial_{+\dot b}\bar\lambda^{\dot aD}
-12(\partial_{+\dot a}\bar\lambda^{\dot aC})\bar\lambda_{\dot b}{}^D\right].
\end{aligned}
$$

This gives $2/3+2/3=4/3$, $4/3+4/3=8/3$, $0+4=4$. At $g^3$ the engine sums for
$c\,\partial\widetilde f$ in units $g^3/(16\pi^2)$ are

| Chain | Engine finite part |
|---|---|
| $[CDE]$ | $i(X\wedge Y)V_{\dot b}/3$ |
| $[ECD]$ | $i(X\wedge Y)V_{\dot b}/6$ |
| $[CED]$ | $i[2(X\wedge Y)V_{\dot b}+X_{\dot b}(Y\wedge V)]/6$ |

The other three chains follow by $(C,X)\leftrightarrow(D,Y)$ with a fermion minus sign.
For example the last numerator at $\dot b=0$ is
$2X_0Y_1V_0-2X_1Y_0V_0+X_0Y_0V_1-X_0Y_1V_0
=X_0Y_0V_1+X_0Y_1V_0-2X_1Y_0V_0$.
Multiplying the three rows by $2i$ gives $-2/3,-1/3,-1/3$ times their respective spinor
polynomials. The exchange terms arise from differentiating the same ordered odd product.
Counting them as separate local monomials as well would double the answer.

For a direct $s_0$ check replace $V\to-2\bar\lambda$ and antisymmetrize the three slots.
In the chain $[CDE]$, with commuting spinors $X,Y,V$ in that order, the residual is a
common factor times
$2(X\wedge Y)V_{\dot b}+(Y\wedge V)X_{\dot b}
-2(X\wedge V)Y_{\dot b}-X_{\dot b}(V\wedge Y)
=2[(X\wedge Y)V_{\dot b}+(Y\wedge V)X_{\dot b}+(V\wedge X)Y_{\dot b}]=0$.
The last identity follows by expanding either component. This tests closure with no
equation of motion and no colour specialization.

## Replay

From the repository root run

```sh
python stage40/ghost/verify.py
OPENBLAS_NUM_THREADS=1 python stage40/ghost/graphs.py
```

The first command uses SymPy to verify both derivative placements at $g^2$, the three saved
$g^3$ runs, the six chain identities, pole cancellation, cubic closure and translation.
The second replays the cubic graphs with NumPy and SymPy. The files [cd0.json](cd0.json)
and [cd1.json](cd1.json) differentiate the curvature. [dc0.json](dc0.json) independently
differentiates the ghost. To regenerate the rows use `graphs.py --write`.

The Stage 36 $g^2$ reader used complex floating contractions followed by rational reconstruction.
The new cubic replay multiplies the angular average by $4\cdot6\cdot8=192$ before contraction
with the hat polynomial. At zero external Taylor degree the denominator has at most five
lines, so $j\le 5-2=3$ in $\prod_{i=0}^{j-1}(4+2i)$. The scale clears every angular denominator.
The replay checks dyadic integrality of the vertex entries, integrated numerator inputs and
scaled outputs before dividing by the scale using SymPy. It still uses the Stage 25 numerical
tensor contractions. The polynomial checks on stored rows are exact. This distinction matters
for interpreting the result as a graph calculation and for any independent regulator audit.

