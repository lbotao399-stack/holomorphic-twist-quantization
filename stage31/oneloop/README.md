# Stage 31 / one loop: the loop-by-loop workflow at one loop, N=1 SYM, standard gauge G_0

> **Superseded (2026-11-30).** The sign question is settled in `stage31/konishisign/README.md`: the printed Q_1 sign is correct in the article's conventions. The engines' exp(+S/ħ) weight is compensated by their −tr source normalization; do not apply the flip list below.


Setting (binding brief `stage31/notes/brief.md`): Costello's heat-kernel regularization, manuscript component action
(`stage23/manuscript_cubic.py`), standard gauge `G_0` of Stage 24 (gauge fermion `tr c'(d.V + iD)`, propagator
`P = int_eps^L G_0 K_t dt`, `[M, G_0] = q^2`), fixed twist `xi = (0,1)`. Theories: pure SYM (pure-gauge vertices only)
and the benchmark adjoint chiral multiplet (`W = y tr(phi^3)/3`, `Wbar = ybar tr(phibar^3)/3`, `y, ybar` formal;
"gauge" = the same at `y = ybar = 0`). Colour: gl(2) double line, external `E01` at `p1 = b`, `E10` at `p2 = c` (or at
`-p1`); pure-gauge loops scale as one index loop (SU(N): divide by 2, multiply by N, as in Stage 24).
**Units: every integrated number is a coefficient of `1/(16 pi^2)`**; momentum symbols `b, c` (components 0..3),
holomorphic `bp_a = p1_{+a}`, `cp_a = p2_{+a}`. Exact arithmetic over `Q(i, sqrt 2)[b, c, g, y, ybar]` throughout;
the only transcendental numbers are `log 2` (bubbles) and `log(3/2)` (triangles), kept as symbols.

Memory: one engine run measured first (`/usr/bin/time -l`, files `out/*.time`): bubbles 0.53 GB (pure) / 1.53 GB
(matter), operator graphs 0.1-0.6 GB, `(s_0 O)^CT` 0.2-1.74 GB (`tr(f f)` with matter); never more than 2 engine
processes at once. Wall times: 70-380 s per operator run, 150-880 s per `(s_0 O)^CT` run.

## 0. Conventions fixed by exact checks (read this first)

| fact | check | file |
|---|---|---|
| CME of the action incl. the quartic vertices `-g^2/4 tr[V,V]^2`, `-g^2 tr([V,phibar][V,phi])`: `M S_4 + (1/2){S_3,S_3} = 0` with `{,}` = `MC.physical_heat`, all three channels, two colour components, pure and with matter; the opposite sign fails | exact | `check_quartic_cme.py` -> `out/check_quartic_cme.json` |
| `Delta_phys(I1 I2) = +{I1, I2}` ; `[M, physical_propagator] = +q^2 Delta_phys` | exact | `check_conventions.py` -> `out/check_conventions.json` |
| hence the article's `d_P` (with `[Q, d_P] = -(Delta_eps - Delta_L)`, `(Q - hbar Delta_L) e^{hbar d_P} = e^{hbar d_P}(Q - hbar Delta_eps)`) is **minus** the Stage 23 `physical_propagator` | derived from the three facts | `ol_engine.propagate` |
| a mode configuration invariant under an affine involution of `q` (bubble `q -> p - q`, tadpole `q -> -q`) contains each Wick pattern twice: weight `w = 1/2`; triangles with distinct external momenta: weight 1 | Wick counting (docstring of `step0_bubbles.py`); the bulk 1/eps lock below holds only for equal tadpole and bubble weights | `step0_bubbles.py` |
| vertex factors: a cut adjacent to `O` (from `+{S,O}_Kcheck`) or between two vertices (from `-(1/hbar)(1/2){S,S}_Kcheck O`) comes with one factor `-1`, so **`s_1 = -(Stage 23/24 engine triangle)`**; all my raw outputs equal `-(Stage 24 raw)` exactly (10 pairs, see Step 3) | derivation (Lemma one-source of `article_rewrite/ch06`) | `step13_operator.py` |

**Sign note (open, reported, not resolved).** Stage 23/24 used `s_1(eta O) = +engine` (`manuscript_konishi.py`:
"defect(eta O) = -eta s1(O)"), i.e. the opposite overall sign. Even cut graphs are insensitive to the propagator sign,
but not to the vertex factor of `exp(-S/hbar)`. If the derivation above is right, the overall sign of `s_1` relative to
`s_0` in Stages 23-27 is flipped; e.g. the Konishi Noether coefficient becomes `-i sqrt2 g^2/(16 pi^2) tr_R(lbar lbar)`
instead of `+...` (Step 4(a)). Kernels, images, pages and every lock below are insensitive to this overall sign; the
Stage 27 literature sign comparison is not.

## Step 0 - the one-loop QME defect and the finite counterterm that restores the QME

Defect (article Lemma one-source, `J^0` part): `O_1 = lim_{eps->0}[ cut graphs + s_0 S^CT_1(eps) ]`, cut graphs =
`w d_P (1/2){S,S}_Kcheck` closed into one loop (bubbles), `-d_P d_P({I_i,I_j}_Kcheck I_k)` (triangles), `-Delta_eps S`
(tadpole; zero: `tr_adj t_A = C^B_{BA} = 0`, and no mode `p = 0`). Counterterms from the unmarked graphs
`G = w d_P d_P(I1 I2) - w d_P S_4` of `-S_1[L] = -S^CT_1 + G`: `G = A_S log(L/eps) + B_S/eps + finite`,
`S^CT_1(eps) = -A_S log eps + B_S/eps` (Costello's minimal scheme).

### 0a. Bilinear part (all external fields, all derivative orders allowed by power counting) - `step0_bubbles.py`

`out/step0_bubbles_{pure,matter}.json` (pure 131 s, matter 329 s). All checks exact:

| check | pure SYM | adjoint matter (y, ybar) |
|---|---|---|
| `M O_1^(2) = 0` (cocycle at quadratic order) | yes | yes |
| 1/eps lock `div(cut) + M B_S = 0` (control with `-M B_S` fails) | yes | yes |
| `M A_S = 0` (log counterterm is BRST+SUSY invariant at quadratic order) | yes | yes |
| no `1/eps^2` | yes | yes |
| reflection symmetry `p -> -p` of `O_1^(2)` | yes | yes |
| class `Pi(p)Pi(-p) O_1^(2) = 0` | yes | yes |
| `O_1^(2) = M F_1^(2)` with `F_1^(2) = K O_1^(2)` (tensor homotopy, symmetrized) | yes | yes |

Results (mode coefficients of `X(p) Y(-p)`, both orderings; `b^2 = b_mu b_mu`):

* **The defect does not vanish.** It is finite, rational (no `log 2`), and `M`-exact. Split by ordinary ghost number
  (`xi` has none): the BRST part (`xi^0`, ordinary ghost 1) is the `c - V` component, the SUSY part (`xi^1`, ordinary
  ghost 0) the `V - lambdabar` and `phibar - psi_-` components:
  * pure SYM: `O_1^(2) = -(9/2) i g^2 b^2 b_mu c(p) V_mu(-p) + (9/2) g^2 b^2 (sigma-structure) V(p) lambdabar(-p) + refl.`
  * matter: the same with `9/2 -> 15/2`, plus `6 sqrt2 i g^2 b^2 phibar(p) psi_-(-p) + refl.`; no `y ybar` terms.
* **QME-restoring finite counterterm** `S^CT_{1,fin} = -F_1`, with
  * pure SYM: `F_1^(2) = -(9/2) g^2 b^2 V_mu(p) V_mu(-p)`, i.e. `F_1^(2) = -(9/4) g^2 int tr(d_nu V_mu d_nu V_mu)`;
  * matter: `F_1^(2) = -(15/4) g^2 int tr(d_nu V_mu d_nu V_mu) - 6 g^2 int tr(d_mu phibar d_mu phi)`.
  It contains **only the fields `V, phi, phibar`** (no antifields, no fermions, no ghosts): a non-transverse gluon
  term `delta_{mu nu} p^2` and a relative `phi`/`psi` kinetic normalization (the heat kernel of `-d^2` breaks the
  BRST and SUSY parts of the QME at one loop by exactly these terms).
* Power counterterms: `B_S = 6 g^2 V.V` (pure), `10 g^2 V.V + 8 g^2 (phibar phi + phi phibar)` (matter):
  `S^CT_{1/eps} = (3 g^2/eps) int tr V_mu V_mu` (pure), `(5 g^2/eps) int tr V_mu V_mu + (8 g^2/eps) int tr(phibar phi)`
  (matter): gluon and scalar mass counterterms of the non-gauge-covariant heat kernel. Their `s_0`-variation cancels
  the 1/eps of the cut bubbles (lock above).
* Log counterterms `A_S` (78 / 81 components): e.g. pure `V V: -4 g^2 (b^2 delta - b b)` (transverse; i.e.
  `S^CT_log = +g^2 log eps int tr f0^2` in these units), `D D: 4 g^2`, `cprime c: 2 g^2 b^2`, ghost/gaugino antifield
  terms (`V^dd c`, `V^dd lambdabar`, `D^dd lambdabar`), and an O(xi^2)-type `lambda_+^dd lambda_+^dd: -8 g^2`;
  matter: `phibar phi: -2 y ybar b^2` (no `g^2`!), `psibar psi: (8 g^2 - 2 y ybar)`, `Fbar F: 2 y ybar`, and SUSY-
  antifield terms `phibar psibar^dd`, `Fbar^dd psibar` `~ 8 sqrt2 g^2`. All are `M`-closed (checked).

### 0b. Trilinear part, ghost channel - `step0_triangles.py`

External legs restricted to `{c, lambdabar_+, lambdabar_-}` (the fields whose projection `pi` lands on the ghost
class `c`; `pi` supports read from `DATA`), 64 internal colour assignments, all three cut placements. On this channel
`F_1^(2)` and the quartic vertices cannot contribute and `M` acts trivially. Result (`out/step0_triangles_pure.json`,
167 s): **every cut-triangle numerator vanishes identically** before integration (no `c lbar lbar` defect, no 1/eps).
Scope: this channel cannot carry the anomaly (a 4d holomorphic anomaly needs `(0,1)`-form legs: the class component
`(c, A, A)`, whose `pi`-support is `{V_mu, D, lambda_+^dd, cprime^dd}` on the `A` legs); that component, and the
trilinear `F_1^(3)` outside the ghost channel, are **not computed** (open; one bulk triangle run per channel with
those external fields plus the quartic-cubic cut bubbles and `{S_3, F_1^(2)}`).

### 0c. Is `O_1` exact? Renormalization freedoms

* **Exactness.** Computed: `O_1` is `s_0`-exact on the full bilinear sector (explicit primitive `F_1^(2)`) and
  vanishes on the trilinear ghost channel. Proved (cohomological argument, not a computation): the obstruction is a
  local cocycle of ghost number 1; for the adjoint (pure SYM or adjoint matter) the only candidate class at these
  quantum numbers is the anomaly `~ d_{abc}` (cubic symmetric invariant), which vanishes; hence `O_1 = s_0 F_1` to
  all field orders, and `F_1^(n>=3)` is fixed recursively by `O_1^(n) - {S_3, F_1^(n-1)} - ... = M F_1^(n)` with the
  same tensor homotopy (`ol_engine.homotopy_K`). The trilinear and higher components of `F_1` outside the ghost
  channel are **not computed** (open).
  With fundamental matter the anomaly class `tr_R(X{Y,Z})` is nonzero for a single fundamental (needs a vector-like
  pair); the adjoint engine cannot test it (open).
* **H^0 directions (classes; they change `d_1`).** In the twisted complex (`xi` fixed) the gauge-coupling direction
  `g d_g S` is `s_0`-exact (article App. C, Stage 30); with matter the classes are the `Wbar`-deformations
  `delta S = d_ybar S` modulo flavour rotations `f.Wbar` (Stage 28 Prop. 8.8, one loop Prop. 8.11). Pure SYM: no
  H^0 direction at this order in the twisted complex (in the untwisted complex: `g d_g S` and the topological
  `theta`-term). These are cited, not recomputed here.
* **s_0-exact directions (field redefinitions; they change `s_1` by `[s_0, .]` and change no page).**
  Generators `{S, int X^dd R}` with `R` a local functional of ghost number 0 and the right twisted weights: the
  rescalings `R = z_X X` of every field (`V, lambda, lambdabar, D, c, cprime, Bprime, phi, psi, F`), the mixings
  allowed by the weights (e.g. `R = a d.V` for `X = D`, `R = a' xi sigma lambdabar`-type SUSY mixings), and changes of
  the gauge fermion. Bilinear parts: `M(int X^dd R)`. The particular finite counterterm forced by the QME is
  `-F_1` (Step 0a); any other admissible finite one-loop counterterm differs from it by an `s_0`-closed `delta S`,
  i.e. by an element of `H^0` plus an `s_0`-exact term from this list.

## Steps 1-3 - `s_1` on two-letter operators `tr(X Y)`

For each ordered letter pair at derivative order 0 (16 ordered pairs = 10 traces), `step13_operator.py` computes all
one-loop graphs whose loop passes through `O` (two-leg output, order `g^2`): the triangle `O - I1 - I2` (unmarked
and with the cut on each of its three lines), the bubble `O - Q4` with a quartic vertex, and the bubble
`O - I` with one output leg (2 -> 1 letters). `step13_s0ct.py` computes the counterterm `(s_0 O)^CT_1` of the
classical variation `P = s_0 O = {S_3, O}` (a three-letter operator): bubbles with two letters of `P` on the loop and
a spectator from `O` **or** from `S_3`. `analysis_ops.py` assembles and checks. Files: `out/op_*.json`,
`out/s0ct_*.json`, `out/analysis_ops.json`.

**Step 1 (counterterms).** `O^CT_1(eps) = A_O log eps - B_O/eps`, `(s_0 O)^CT_1(eps) = A_P log eps - B_P/eps`.
No 1/eps (`B_O = B_P = 0`) for any two-letter operator.

**Step 2 (cut graphs).** Finite, no 1/eps, `log(3/2)` only in the raw output of `tr(f ...)`; exactly `-(Stage 24
raw)` for all 10 matter pairs (`(C)` column). The `Q` and 2->1 cut bubbles vanish for all pairs.

**Step 3 (`s_1`).** `s_1 O = cut_finite + {S^CT_fin, O}_0 = cut_finite - {F_1, O}_0`
(minimal operator scheme `O_fin = 0`). Computed: `{F_1, O}_0 = 0` for every pair. Reason: `F_1^(2)` contains only the
fields `V, phi, phibar` and no antifield, so `{F_1, O}` pairs `dF_1/dX` with `dO/dX^dd`; the only antifields in the
letters are `lambda_-^dd` (in `f`) and `Fbar^dd` (in `Psi`), and `lambda_-`, `Fbar` do not occur in `F_1`. So the
QME-restoring counterterm is invisible on all letters, and `s_1 O` (two-leg output) = the cut graphs.

Table (`summarize.py`, from `out/analysis_ops.json`; 16 runs: the 10 order-0 traces with matter, the pure-gauge
traces in pure SYM, Konishi at `W = Wbar = 0` at derivative orders 0 and 1). Classes are `s_1 O` (eta-coefficient
for odd `O`, my sign) on holomorphic zero-form legs, `bp`/`cp` the `+a` components of the leg momenta; "(=)" marks
equality of the raw output with `-(Stage 24 raw)`. Every check other than the bare `(L)` (which ignores `(s_0 O)^CT`)
passes for all 16 rows.

| tr(X Y) | theory | log(L/eps) mixing A_O (field content) | (s_0 O)^CT: A_P terms | lock (L') | cut finite: rational + log(3/2) terms (= -Stage 24) | class of s_1 O on holomorphic legs (units g^2/16pi^2, gl(2)) | M(s_1 O)=0 |
|---|---|---|---|---|---|---|---|
| tr(f f) | matter | V0 V0, V0 V1, V0 V2, V0 V3, V0 lambda_-^ddagger, V1 V1, V1 V2, V1 V3, V1 lambda_-^ddagger, V2 V2, V2 V3, V2 lambda_-^ddagger, V3 V3, V3 lambda_-^ddagger | 30 | True | 34 + 30 (=) | cf: 4*I*g**2*(bp1*cp2 - bp2*cp1); fc: -4*I*g**2*(bp1*cp2 - bp2*cp1); phibarPsi: 4*sqrt(2)*I*g**2*(bp1*cp2 - bp2*cp1); Psiphibar: -4*sqrt(2)*I*g**2*(bp1*cp2 - bp2*cp1) | True |
| tr(f f) | pure | V0 V0, V0 V1, V0 V2, V0 V3, V0 lambda_-^ddagger, V1 V1, V1 V2, V1 V3, V1 lambda_-^ddagger, V2 V2, V2 V3, V2 lambda_-^ddagger, V3 V3, V3 lambda_-^ddagger | 30 | True | 30 + 30  | cf: 4*I*g**2*(bp1*cp2 - bp2*cp1); fc: -4*I*g**2*(bp1*cp2 - bp2*cp1) | True |
| tr(f Psi) | matter | V0 bar_F^ddagger, V0 psi_+, V1 bar_F^ddagger, V1 psi_+, V2 bar_F^ddagger, V2 psi_+, V3 bar_F^ddagger, V3 psi_+ | 22 | True | 12 + 12 (=) | cPsi: -4*I*g**2*(bp1*cp2 - bp2*cp1); Psic: -4*I*g**2*(bp1*cp2 - bp2*cp1) | True |
| tr(f phibar) | matter | V0 bar_phi, V1 bar_phi, V2 bar_phi, V3 bar_phi | 6 | True | 6 + 6 (=) | cphibar: 4*I*g**2*(bp1*cp2 - bp2*cp1); phibarc: -4*I*g**2*(bp1*cp2 - bp2*cp1) | True |
| tr(Psi Psi) | matter | 0 | 0 | True | 0 + 0 (=) | 0 | True |
| tr(c f) | matter | V0 bar_lambda_dot-, V0 c, V1 bar_lambda_dot+, V1 c, V2 bar_lambda_dot+, V2 c, V3 bar_lambda_dot-, V3 c | 7 | True | 5 + 3 (=) | cc: -4*I*g**2*(bp1*cp2 - bp2*cp1) | True |
| tr(c f) | pure | V0 bar_lambda_dot-, V0 c, V1 bar_lambda_dot+, V1 c, V2 bar_lambda_dot+, V2 c, V3 bar_lambda_dot-, V3 c | 3 | True | 5 + 3  | cc: -4*I*g**2*(bp1*cp2 - bp2*cp1) | True |
| tr(c Psi) | matter | 0 | 2 | True | 0 + 0 (=) | 0 | True |
| tr(c c) | matter | 0 | 0 | True | 0 + 0 (=) | 0 | True |
| tr(c c) | pure | 0 | 0 | True | 0 + 0  | 0 | True |
| tr(c phibar) | matter | 0 | 0 | True | 0 + 0 (=) | 0 | True |
| tr(phibar1 Psi) | gauge | V0 bar_lambda_dot+, V0 bar_lambda_dot-, V1 bar_lambda_dot+, V2 bar_lambda_dot+, V3 bar_lambda_dot+, V3 bar_lambda_dot- | 4 | True | 4 + 4  | cc: -sqrt(2)*g**2*(bp1 + cp1)*(bp1*cp2 - bp2*cp1) | True |
| tr(phibar Psi1) | gauge | V0 bar_lambda_dot+, V0 bar_lambda_dot-, V1 bar_lambda_dot+, V2 bar_lambda_dot+, V3 bar_lambda_dot+, V3 bar_lambda_dot- | 4 | True | 4 + 4  | cc: -sqrt(2)*g**2*(bp1 + cp1)*(bp1*cp2 - bp2*cp1) | True |
| tr(phibar Psi) | gauge | 0 | 0 | True | 4 + 0  | cc: 2*sqrt(2)*I*g**2*(bp1*cp2 - bp2*cp1) | True |
| tr(phibar Psi) | matter | bar_phi psi_+ | 2 | True | 4 + 2 (=) | cc: 2*sqrt(2)*I*g**2*(bp1*cp2 - bp2*cp1) | True |
| tr(phibar phibar) | matter | 0 | 0 | True | 0 + 0 (=) | 0 | True |

**The three-counterterm relation (Lemma composite-ct-trio)**, at `log eps`:
`(s_0 O)^CT - s_0(O^CT) - {S^CT, O}_0 = div(cut) = 0`, i.e. `M A_O - {A_S, O}_0 = A_P`, all three computed
independently from unmarked graphs. Column "lock (L')". At `1/eps` it holds trivially (all terms zero).

* **Konishi** `tr(phibar Psi)` at `W = Wbar = 0` (theory "gauge"): `A_O = 0` at derivative order 0 - **the 1PI-in-O
  logarithm vanishes in
  G_0**, at the integrand level (the `q^2` terms cancel in the `phibar psi_+`/`Fbar^dd phibar` channels; the `lbar V`
  channel's `q^2` terms average to zero, as the article says); `{A_S, O} = 0`; `P = s_0 O = 0`. The lock holds
  trivially and `O^CT_Kon = 0`. This **contradicts** article Lemma composite-ct-trio(2), which states
  `O^CT,std_Kon = -g^2 C_2(R)/(16 pi^2) log(eps mu^2) O_Kon != 0`. Likely mechanism (supported by the propagator, not
  by a per-graph decomposition): the gauge fermion `c'(d.V + iD)` makes `V-D` mix (`<D V_mu> ~ q_mu`, `<D D> ~ q^2`),
  and the `phibar [D, phi]` exchange cancels the gluon-exchange `q^2`. With `W, Wbar != 0` (theory "matter") the
  relation is nontrivial and holds exactly: `A_O = -4 y ybar O_Kon` (Yukawa anomalous dimension), `{A_S, O} ~ y ybar`
  (`Fbar F`, `psibar psi` log counterterms), and `(s_0 O)^CT = A_P log eps` with `A_P = -6 sqrt2 i y ybar (F phibar)`
  (mixing of the Konishi-anomaly operator `s_0 O_Kon ~ ybar tr(phibar^3)` into the `F` equation of motion).
  At derivative order 1 (`tr(phibar D_{+1} Psi)`, `tr(D_{+1} phibar Psi)`, ordinary derivative, so `s_0 O != 0`):
  `A_O != 0` (log mixing into `V lbar`), `A_P` has 4 terms, and the relation holds exactly.
* **tr(f f)** (pure SYM) and **tr(c f)** (matter): `A_O != 0` (log mixing of the linear letter `f_lin` into the
  gauge-variant bilinears `V_mu V_nu`, `lambda_-^dd V` for `tr(f f)`; into `c c`, `lbar lbar`, `V lbar` for `tr(c f)`),
  `{A_S, O} != 0` and `P = s_0 O != 0` (the letters are the linear `iota` columns, not their covariant completions).
  **The relation `M A_O - {A_S, O}_0 = A_P` holds exactly** for both (24 + 30 terms for `tr(f f)`; 16 + 7 for
  `tr(c f)`): the operator counterterm, the bulk counterterm and the counterterm of `s_0 O` are three independent
  sets of unmarked graphs. `(s_0 O)^CT` needs both bubble topologies of `P` (spectator from `O` and from `S_3`);
  with the first alone the relation fails (first version of `step13_s0ct.py`).
* `tr(phibar phibar)` (matter): the 2->1 graph has `log(L/eps)` coefficient `-4 y F(-p0)` (mixing into the `Fbar`
  equation of motion), no counterterm of two letters.

**"s_1 involves at most 2 input letters" (proved, and checked).** Proof: a connected one-loop graph has exactly one
cycle; if the loop avoids `O` the graph belongs to the bulk defect (zero after Step 0) or is a self-energy renormalized
by `S^CT`; if it passes through `O` it uses exactly two half-edges at `O`, i.e. two letters (two-site) or two fields of
one composite letter (one-site, e.g. `(ig/2)[V_{+1},V_{+2}]` in `f`), and every other letter of `O` roots a tree that
cannot return to the loop (a second cycle). The counterterm terms `{S^CT_1, O}_0` and `(s_0 O)^CT` act on one letter,
resp. through the same one-loop graphs of `s_0 O`. Hence `s_1 = sum over pairs (two-site) + sum over letters
(one-site)`. Check: Stage 24 `q1_density.py` (operator `tr(X Y Z)` with a spectator, all 16 ordered pairs, order
<= 1): the density is independent of the spectator face (`stage24/q1_density.json`, "planar ... true").

## Step 4 - consistency and the freedoms acting on `s_1`

* **`s_0 s_1 + s_1 s_0 = 0`** (order-hbar part of `shat^2 = 0`) on the two-leg output: for `O` with `s_0 O = 0` at
  quadratic order this is `M(s_1 O)^(2) = 0`; more precisely `M(cut graphs) = {O_1, O}` (the defect acts through the
  bracket) and `{O_1, O} = 0` for all letters. Computed: `M(s_1 O)^(2) = 0` exactly for all 10 pairs (both the rational
  and the `log(3/2)` parts; column `M(s_1 O)=0`). For a non-closed operator the identity also needs
  `s_1(s_0 O)^(2)`: for `O = tr(c f)` (matter) the cut bubbles of the three-letter `P = s_0 O` (both topologies, both
  cut lines) vanish identically and `{F_1, P} = 0`, so `s_0 s_1 O + s_1 s_0 O = 0` holds on the two-leg output
  (`step13_s0ct.py c - b - matter --cut` -> `out/s0ct_c_b_matter.json`).
* **(a) finite operator counterterm `zeta_1`: `s_1 -> s_1 + [s_0, zeta_1]`.** Konishi BRST representative shift
  (`step4_examples.py` -> `out/step4_examples.json`): `s_1(eta O_Kon) = alpha eta tr((D_+ c) lbar)` with
  `alpha = -2 sqrt2 i g^2` exactly (gl(2) units, eta-form); `M(eta tr(V_+ lbar)) = -eta[tr((D_+c) lbar) - 2 tr(lbar lbar)]`;
  `zeta_1(O_Kon) = kappa tr(V_{+a} lbar^a)` with `kappa = -2 sqrt2 i g^2` gives exactly
  `s_1'(eta O_Kon) = 2 alpha eta tr(lbar_a lbar^a)` (no ghost term left). This is the Stage 23 result with the overall
  sign of the sign note.
* **(b) finite action counterterm `z`: `s_1 -> s_1 + {z, -}`.** (b1) `z = -F_1` (QME restoration): `{F_1, O} = 0` on
  all letters (computed, column `(K)` in `out/analysis_ops.json`). (b2) coupling `ybar -> ybar + hbar z`:
  `{z d_ybar S, O} = z d_ybar(s_0 O)`; for Konishi this is `z` times the tree-level Konishi-anomaly term
  `d_ybar s_0 O_Kon ~ tr(phibar d_phibar Wbar)` (`P != 0` only with `ybar`, see `out/s0ct_g_be_matter.json`).
  (b3) field redefinition `z = {S, G}`: `{{S,G},O} = s_0{G,O} - {G, s_0 O}` (Jacobi), i.e. `[s_0, {G,-}]` - no page
  changes.

## Step 5 - cohomology: `d_1` on BPS_1 and the letters needed at two loops

`step5_cohomology.py` (two-letter sector, Stage 24 classes for all 170 patterns with total derivative order <= 2,
G_0; my sign) and `step5_threeletter.py` (three-letter words without derivatives, from the two-site density).
`E_1` two-letter space `V_n` = span of the tree classes of `tr(D^a X D^b Y)`, every `c` differentiated
(`D c = 2 lbar` mod `s_0`); only the letter-preserving part `d_1^(2->2): V_n -> V_{n+2}` is used.

| sector | pure SYM | adjoint matter (y, ybar) |
|---|---|---|
| `V_0` (no derivative) | `{tr(f f)}`, rank 1: **lifted** | dim 5, rank 4; kernel `tr(phibar phibar)` (**protected**) |
| `V_1` | dim 4, rank 4 (`E_2 = 0`) | dim 24, rank 8, kernel 16 (`E_2 = 16`, no incoming `d_1`) |
| `V_2` | dim 14, ker 2, image of `V_0`: 1 -> `E_2 = 1` (the glueball `tr(lbar lbar)`, protected) | dim 68, ker 44, image 4 -> `E_2 = 40`; `tr(lbar lbar)` is exact |

`d_1` on `V_0` (units `g^2/16pi^2`, my sign; `eps^{12} = 1`):
`tr(f f) -> -4i g^2 [tr(D_1c D_2f) - tr(D_2c D_1f)] (- 4 sqrt2 i g^2 [tr(D_1phibar D_2Psi) - (1<->2)] with matter)`,
`tr(f phibar) -> -4i g^2 [tr(D_1c D_2phibar) - (1<->2)]`, `tr(f Psi) -> -4i g^2 [tr(D_1c D_2Psi) - (1<->2)]`,
`tr(phibar phibar) -> 0`, **`tr(phibar Psi) -> 2 sqrt2 i g^2 tr(D_1c D_2c)`** (Konishi lifted, its partner
`tr(lbar lbar)` becomes exact: the one-loop Konishi anomaly).

Three-letter words, no derivatives (`out/step5_threeletter.json`): with `ybar != 0` the kernel of `d_1^(3->3)` is
spanned by `tr(phibar^3)` alone; at `ybar = 0` also `tr(f Psi Psi)` and `tr(Psi^3)`; pure SYM: `tr(f f f)` is lifted.
(Letter-raising `2 -> 3` parts of `s_1`, scheme dependent, can also map into this sector; not included.)

**Data needed at two loops** (recorded here, used by `stage31/twoloop`):
1. bulk: `S^CT_1 = -A_S log eps + B_S/eps - F_1` (`out/step0_bubbles_*.json`; trilinear `F_1` outside the ghost
   channel still to be computed);
2. operators: `O^CT_1 = A_O log eps` for each two-letter word (`out/op_*.json`), and `(s_0 O)^CT_1 = A_P log eps`;
3. representatives: Konishi needs `x_1 = zeta_1(O_Kon) = kappa tr(V_+ lbar)` (Step 4a) to make `s_1` ghost-free; the
   letters keep their tree form (the `1 -> 1` part of `s_1` on a single letter vanishes in the minimal scheme: no loop
   passes through one field and `{F_1^(2), X} = 0`; its `1 -> 2` part, from `F_1^(3)` and `(s_0 X)^CT`, is not computed);
   the covariant completion `(ig/2)[V_{+1},V_{+2}]` of `f` is needed from `g^3` on;
4. two-loop inputs from Step 5: the lifted pairs (Konishi, `tr(f f)`, `tr(f phibar)`, `tr(f Psi)`) leave `E_2`; the
   surviving classes (`tr(phibar^2)`, `tr(phibar^3)`, pure-SYM glueball) are where `d_2` can act.

## Proved / computed / open

* **Computed (exact, scripts above):** quartic CME; engine sign conventions; bilinear QME defect (pure, matter) and
  its primitive `F_1^(2)`; bulk 1/eps and log locks; trilinear ghost-channel defect = 0; operator counterterms
  `A_O, B_O, A_P, B_P` and cut graphs for all 10 order-0 traces (pure SYM where meaningful); the three-counterterm
  relation at `log eps` (column `lock (L')`); `M(s_1 O)^(2) = 0`; Konishi BRST shift; `d_1` on `V_0, V_1, V_2` and on
  three-letter order-0 words.
* **Proved (argument in this README):** at most two input letters; `{F_1^(2), letter} = 0`; vanishing of the `1 -> 1`
  part of `s_1` on single letters in the minimal scheme. Argued, relying on the standard classification of the
  ghost-number-1 local cohomology (not re-derived here): exactness of `O_1` to all field orders for adjoint matter
  (the only candidate class, the anomaly, is proportional to `d_{abc} = 0`).
* **Reused, not recomputed:** Stage 24 classes for derivative orders 1-2 (Step 5); H^0 statements of Stages 28/30.
* **Open:** the overall sign of `s_1` vs Stages 23-27 (sign note); trilinear/quartic `F_1` and the anomaly class
  component `(c, A, A)` outside the ghost channel; fundamental matter (anomaly); `2 -> 3` letter-raising parts of
  `s_1` in the cohomology; counterterm locks at derivative order >= 1 beyond Konishi order 1 (cut graphs at orders
  1-2 are Stage 24's); the article's nonzero Konishi counterterm claim (contradicted here in G_0; the article text is
  not edited).

## Files

| script | what | output |
|---|---|---|
| `ol_engine.py` | shared engine: general momentum modes, sector vertices, quartic vertices, article-sign `d_P`, exact E-gon integrals (cut: finite and 1/eps; unmarked: log(L/eps), 1/eps, 1/eps^2), tensor homotopy `K`, projectors | - |
| `check_quartic_cme.py` | quartic CME of the action with the added quartic vertices | `out/check_quartic_cme.json` |
| `check_conventions.py` | Laplacian/bracket sign, `[M, d_P]` sign | `out/check_conventions.json` |
| `step0_bubbles.py pure\|matter` | Step 0 bilinear: defect, `S^CT_1`, locks, `F_1^(2)` | `out/step0_bubbles_*.json` |
| `step0_triangles.py pure` | Step 0 trilinear ghost channel | `out/step0_triangles_pure.json` |
| `step13_operator.py X dX Y dY theory` | Steps 1-2: unmarked and cut graphs through `O` | `out/op_*.json` |
| `step13_s0ct.py X dX Y dY theory [--cut]` | Step 1: `(s_0 O)^CT_1` (and with `--cut` the two-leg `s_1(s_0 O)`) | `out/s0ct_*.json` |
| `analysis_ops.py` | Steps 3-4: assembly of `s_1`, locks, closure, comparison with Stage 24 | `out/analysis_ops.json` |
| `step4_examples.py` | Step 4(a): Konishi BRST representative shift | `out/step4_examples.json` |
| `step5_cohomology.py`, `step5_threeletter.py` | Step 5: `d_1` on two- and three-letter words | `out/step5_*.json` |
| `summarize.py` | the Step 3 table | (README) |
| `run_ops.sh`, `run_s0.sh` | two-lane drivers (at most 2 engine processes) | `out/*.log`, `out/*.time` (peak RSS) |
