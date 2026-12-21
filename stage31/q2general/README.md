# Stage 31 / q2general: the two-loop supercharge $Q_2$ of a general four-dimensional $\mathcal N=1$ gauge theory

Theory: compact $\mathfrak g$ with $[t_A,t_B]=iC^C{}_{AB}t_C$, any finite-dimensional unitary matter representation $\mathcal R$
(generators $(t_A)^I{}_J$, cubic anomaly cancelled), renormalizable $W$, $\bar W=\frac16\bar W^{IJK}\bar\phi_I\bar\phi_J\bar\phi_K$
(+ mass + linear). Letters $c^A$, $\hat f_A:=\kappa_{AB}\hat f^B$, $\bar\phi_I$, $\hat\psi_+{}^I$; $\bar\lambda_{\dot a}=\frac12\partial_{+\dot a}c$.
Scheme: the twist-adapted one ($\bar W(\hbar)=\bar W$, Theorem thm:ct-independence; physical $s_n$ = holomorphic $s_n$ on letters,
Proposition prop:connection(2)), in which $Q_2$ is purely the $3\to2$ fan. In every other scheme the $3\to2$ part is the same
(Proposition prop:letter-grading-invariance); the $2\to2$ and letter-raising parts are scheme choices and are not computed here.

## Reproduction from the present sources

Run in this directory.

```sh
python3 planar_check.py
for convention in C111 preC111 C135
do
    Q2_SIGNS="$convention" python3 check_n1.py
done
```

The planar comparison fixes the preC111 letter map used in §3a for every value of the environment variable. It requires all eight identifications and twenty nonzero triples. With the previous implicit C111 default it silently accepted zero identifications.

The singular vectors spanning the space of invariant cubic tensors may undergo an arbitrary unitary rotation. In `check_n1.py` the seed now generates a vector on sorted triples, which is projected onto that space. The projection is tested under a change of basis. The former seed in singular-vector coordinates remains a separate test. The two seeds describe different numerical superpotentials. The displayed sample maxima have been regenerated accordingly. The pairing is unchanged.

For a fixed representation the one-loop chain has at most one cubic superpotential tensor. Two such vertices expose two $\bar\phi$ legs to the internal pairing, whose $\bar\phi,\bar\phi$ entry is zero. Consequently the intercept and the individual invariant directions suffice. There are $16(10+13+10)=528$ ordered-pair checks including the ten former samples for each sign convention. For the individual symbolic networks see [symbolic.py](symbolic.py).

## 0. Sign convention switch (C111, 2026-11-30)

The author's comment C111 sets $s_{\rm BRST}V_\mu{}^A=-(\nabla_\mu c)^A$ and $\delta_{\rm gauge}\phi=+igc^At_A\phi$, i.e. the
involution $(c,c^\ddagger,c',c'^\ddagger,B',B'^\ddagger)\mapsto-(\dots)$, $(c_{\rm hol},b)\mapsto-(c_{\rm hol},b)$ of the earlier
article. `chain.py` now carries a switch, environment variable `Q2_SIGNS` in {`C111` (default), `preC111`}:

* **C111 (current article).** Physical $s_0$: $sc=-\frac g2Ccc$, $s\bar\phi=-igc\bar\phi t$, $s\hat\psi=+igct\hat\psi-i\sqrt2\partial\bar W$,
  $s\hat f_A=-gC^E{}_{AB}c^B\hat f_E+2\sqrt2g\bar\phi t_A\hat\psi$; dictionary $\hat f_A=-4b_A$, $\partial_{+\dot a}c=-2\bar\lambda_{\dot a}$
  ($\pi_\infty\bar\lambda=-\frac12\partial_+c^{(0)}$). In twisted letters this is the published (2.5) **as printed**; the twisted pairing
  $M_{cb}=-M_{bc}=-1$, $M_{\gamma\beta}=-M_{\beta\gamma}=-1$ is unchanged, the physical one is $M_{c\hat f}=-M_{\hat fc}=+4$, $M_{\bar\phi\hat\psi}=-i\sqrt2$.
  Every physical tensor entry ($S_X$, $M$, $B_n$, eq:all-16-general) with an odd number of $c$ letters among inputs and outputs flips sign.
* **preC111.** The previous convention (published (2.5) with $g\to-g$, $\hat f_A=4b_A$); outputs carry the suffix `_preC111`
  (`check_n1_preC111.json`, `q2_table_preC111.json`, `q2_general_table_preC111.tex`, `closure_preC111.json`,
  `q2_operator_examples_preC111.json`; these reproduce the earlier committed files, B_1 and B_2 identical). Sections 1–9 below
  were written in the preC111 convention (formulas, tables, `planar_check.json`); read them through the involution rule.

Re-verification in the C111 convention (all one process each, peak memory ≤ 1.1 GB):
* `check_n1.py`: the printed C111 eq:all-16-general (`chain.all16_general_C111`, transcribed from `source_new/sec3_dr_oneloop.tex`)
  equals the involution of the preC111 kernel exactly (max dev 0); the least-squares fit of the four pairing constants against it
  gives again $(-1,+1,-1,+1)$ to $10^{-13}$, worst entry deviation $3.6\cdot10^{-15}$ (`check_n1.json`).
* `symbolic.py`: symbolic networks vs engine $3.6\cdot10^{-15}$ ($n=1$), $1.4\cdot10^{-14}$ ($n=2$); $B_1$ = printed C111 eq:all-16-general
  network by network on all 16 pairs; same 20 nonzero triples and coupling structures; every $B_2$ entry is the preC111 entry times
  $(-1)^{\#c}$ (35 terms, 0 violations). Output: `q2_general_table.tex` (now in the article as `ch07b_table.tex`), `q2_table.json`.
* `closure.py triples triples_big quads mass anomalous controls` (`closure_all.log`, `closure.json`): $\hbar^0\le5.9\cdot10^{-14}$,
  $\hbar^1\le7.9\cdot10^{-15}$, $\hbar^2\le2.1\cdot10^{-14}$ (relative) on every set, as before; anomalous and negative controls fail at order one.
  Peak 0.71 GB, 657 s.
* `q2_operator.py`: Examples 1, 2 unchanged; Example 4 (four-letter spectator) $c\hat f$ term now $+\frac{40}{3}$ (one $c$ output),
  deviation $\le 9\cdot10^{-14}$; reversal check $\le10^{-15}$.
* `fff_planar.py`: planar per-face class on $\mathrm{tr}(\cdots\hat f\hat f\hat f\cdots)$ at order 0: $+(N/16\pi^2)^2\frac{g^3}6[(\partial\partial c)(\partial\partial\hat f)-(\partial\partial\hat f)(\partial\partial c)]$
  in the anti-Hermitian basis of appendix B, equal to eq:bmhv-s2 (fit residual $4\cdot10^{-14}$); $-\frac16$ in preC111.

## 0b. Convention C135 (2026-12-02)

The author's comment C135 sets the standard $\nabla_\mu=\partial_\mu-igV_\mu$, $s_{\rm BRST}V=-\nabla c$, $\delta\phi=-igct\phi$,
$sc=+\frac g2Ccc$: this is C111 with $g\to-g$ in every formula. `Q2_SIGNS=C135` (outputs with suffix `_C135`) builds the
C111 tensors with $g\to-g$; the dictionary ($\hat f_A=-4b_A$, $\partial_+c=-2\bar\lambda$) and the pairing $M$ are those of C111.
`symbolic.py` in C135: networks vs engine $3.6\cdot10^{-15}$ ($n=1$), $1.4\cdot10^{-14}$ ($n=2$); $B_1$ = C135 eq:all-16-general
(C111 with $g\to-g$) network by network on all 16 pairs; 20 nonzero triples; the 25 $g^3$ entries of $B_2$ flip sign relative to
C111 and the 10 $g^2\bar W$ entries are unchanged (`q2_general_table_C135.tex`, now `article_rewrite/ch07b_table.tex`).
`fff_planar.py` in C135: Hermitian-basis $(c\hat f)$ coefficient $+i/6$ (C111: $-i/6$); in the anti-Hermitian basis
$T_A=-it_A$ of the C135 appendix A this is again $+\frac16$, since matrix-form identities are invariant under the change.

## 1. The formula

$$
Q_2\,\mathcal O=\frac{1}{2(32\pi^2)^2}\sum_{(r_0,r_1,r_2)}\epsilon_K(r)\sum_{E,E'}B_2(X_{r_0},X_{r_1},X_{r_2})_{EE'}
\int_{R_2}d^2\alpha\,d^2\beta\,(\nabla_{+\dot a}\nabla_{+\dot b}E)(x+\zeta)\,(\nabla_+{}^{\dot a}\nabla_+{}^{\dot b}E')(x+\zeta')\;\mathcal O_{\hat r}
$$

* Sum over **ordered** triples of distinct letter slots of the word $\mathcal O=X_1\cdots X_m$; $\epsilon_K(r)$ = Koszul sign of moving
  $X_{r_0}X_{r_1}X_{r_2}$ (in this order) to the front; the other letters stay as spectators in their order. $Q_2$ is a differential
  operator of order 3. The $\frac12$ removes the chain reversal (each fan is counted by both orientations; checked in §3e).
* Chain: $B_2(X,Y,Z)_{EE'}=(S_XMS_YMS_Z)_{EE'}$ with the tree-level tensors $(S_X)_{EU}=\partial_E\partial_U(s_0X)$
  (graded second derivatives, so $s_0X|_{\rm bilinear}=\frac12\sum S_{EU}EU$) of the article's $s_0$:
  $s_0c^A=\frac g2C^A{}_{BC}c^Bc^C$, $s_0\bar\phi_I=igc^A\bar\phi_J(t_A)^J{}_I$,
  $s_0\hat\psi^I=-igc^A(t_A)^I{}_J\hat\psi^J-\frac{i}{\sqrt2}\bar W^{IJK}\bar\phi_J\bar\phi_K$,
  $s_0\hat f_A=gC^E{}_{AB}c^B\hat f_E+2\sqrt2g\,\bar\phi_J(t_A)^J{}_I\hat\psi^I$:

  | $X$ | nonzero $(S_X)_{EU}$ |
  |---|---|
  | $c^A$ | $(c^D,c^E)$: $gC^A{}_{DE}$ |
  | $\bar\phi_I$ | $(c^D,\bar\phi_L)=(\bar\phi_L,c^D)$: $ig(t_D)^L{}_I$ |
  | $\hat\psi^I$ | $(c^D,\hat\psi^L)=-(\hat\psi^L,c^D)$: $-ig(t_D)^I{}_L$; $(\bar\phi_L,\bar\phi_M)$: $-i\sqrt2\bar W^{ILM}$ |
  | $\hat f_A$ | $(c^D,\hat f_E)=(\hat f_E,c^D)$: $gC^E{}_{AD}$; $(\bar\phi_L,\hat\psi^M)=(\hat\psi^M,\bar\phi_L)$: $2\sqrt2g(t_A)^L{}_M$ |

  One-loop pairing (§2): $M_{c^A\hat f_B}=-M_{\hat f_Bc^A}=-4\delta^A_B$, $M_{\bar\phi_I\hat\psi^J}=-M_{\hat\psi^J\bar\phi_I}=-i\sqrt2\,\delta_I^J$
  ($=-1\times$ the article's fibre pairing $\{c^A,\hat f_B\}=4\delta$, $\{\bar\phi_I,\hat\psi^J\}=i\sqrt2\delta$).
* Cell and points (eq:sum-Rn, eq:fan-output-points at $n=2$): $R_2=\{(\alpha,\beta)\in\Delta^2\times\Delta^2:\alpha_0/\beta_0\ge\alpha_1/\beta_1\ge\alpha_2/\beta_2\}$,
  flat measure, $\mathrm{vol}=1/24$; for inputs $e^{\theta_r\cdot\nabla}X_{r}$ (chain position $r$) the outputs sit at
  $\zeta=\sum_r\alpha_r\theta_r$, $\zeta'=\sum_r\beta_r\theta_r$. **Derivative rule:** a $\nabla_{+\dot a}$ on the input at chain
  position $k$ becomes $\alpha_k\nabla_{+\dot a}$ on $E$ plus $\beta_k\nabla_{+\dot a}$ on $E'$; strings on each output are symmetrized
  (covariantization rule eq:covariantization-rule); output $\partial_{+(\dot a_1}\cdots\partial_{+\dot a_k)}c\mapsto2\nabla_{+(\dot a_1}\cdots\bar\lambda_{\dot a_k)}$
  ($k\ge2$ always at $n=2$). Moments $\int_{R_2}\prod\alpha_r^{p_r}\beta_r^{q_r}$: `region.json` (all 210 with $|p|+|q|\le4$);
  $\langle\alpha\rangle=(\frac12,\frac13,\frac16)$, $\langle\beta\rangle=(\frac16,\frac13,\frac12)$, $24\int\mu_{01}=24\int\mu_{12}=\frac19$,
  $24\int\mu_{02}=\frac29$ with $\mu_{pq}=\alpha_p\beta_q-\alpha_q\beta_p$. An $\epsilon$-contracted input pair
  $(\nabla_aX_p)(\nabla^aX_q)$ becomes $\mu_{pq}\,(\nabla_a\cdot)\otimes(\nabla^a\cdot)$ on the outputs.
* **The 64 triples.** 20 are nonzero, 44 vanish identically. Table (physical letters, free indices, one tensor network per entry):
  `q2_general_table.tex` (LaTeX fragment, article macros; compiles against the article preamble), `q2_table.json` ($B_1$, $B_2$).
  Nonzero: all 8 triples of $\{\hat f,\hat\psi\}$; $(c,\hat f,\hat f)$ in 3 orders; $\bar\phi$ with $\hat f\hat f$ (3 orders) and with
  $\hat f\hat\psi$ (6 orders). E.g. $B_2(\hat f_A,\hat f_B,\hat f_C)$: $(c^D,\hat f_E)$: $16g^3C^E{}_{CF}C^F{}_{BG}C^G{}_{AD}$;
  $(\hat f_D,c^E)$: $16g^3C^D{}_{AF}C^F{}_{BG}C^G{}_{CE}$; $(\bar\phi_L,\hat\psi^M)$: $-32\sqrt2g^3(t_At_Bt_C)^L{}_M$;
  $(\hat\psi^L,\bar\phi_M)$: $-32\sqrt2g^3(t_Ct_Bt_A)^M{}_L$. $B_2(\hat\psi^I,\hat\psi^J,\hat\psi^K)$: $(c^D,c^E)$:
  $-2\sqrt2ig^2\bar W^{JNP}(t_D)^I{}_N(t_E)^K{}_P$.

Twisted form (same content): letters $(c^A,b_A,\gamma_I,\beta^I)$ with $\bar\phi=\gamma$, $\hat\psi=i\sqrt2\beta$, $\hat f_A=4b_A$
(prop:bps-letter-dict); $S$ from published (2.5) **with $g\to-g$** (§2), $M_{cb}=-M_{bc}=-1$, $M_{\gamma\beta}=-M_{\beta\gamma}=-1$
(`chain.py`, `M_EXACT`); $B^{\rm phys}=\prod s_{X_r}B^{\rm tw}/(s_Es_{E'})$, $s=(1,4,1,i\sqrt2)$.

## 2. Normalization (Step 1)

* **Sign convention.** The article's physical $s_0$ (ch02/ch03/ch05/appendix A: $sc=+\frac g2Ccc$, $s\bar\phi=+igc\bar\phi t$,
  $s\hat\psi=-igct\hat\psi-i\sqrt2\partial\bar W$, $s\hat f\ni+2\sqrt2g\bar\phi t\hat\psi$) read through the dictionary is the published
  (2.5) with $g\to-g$, $\bar W$ unchanged (the article's $I_{\rm hol}$, ch05 l.205, is $-1\times$ the published density). Detected by the
  fit: with the published signs every one-loop entry matched with ratio exactly $\pm1$, all $g^2$ entries with one pairing and all
  $g\bar W$ entries with the opposite sign.
* **Fit.** $B_1=S_XMS_Y$ is linear in the four pairing constants; least squares over 10 theories × 16 pairs × all outputs gives
  $(m_{cb},m_{bc},m_{\gamma\beta},m_{\beta\gamma})=(-1,+1,-1,+1)$ to $10^{-13}$; with the exact values every entry agrees to
  $3.6\cdot10^{-15}$, including the six vanishing pairs (`check_n1.py` → `check_n1.json`). $M$ comes out graded-antisymmetric.
* **Symbolic.** $B_1$ built as tensor networks equals eq:all-16-general **network by network** on all 16 pairs, with no Lie
  algebra chosen and no identity used (canonical renaming only; `symbolic.py`, key "B_1 = eq:all-16-general ..." in `q2_table.json`).
* Test theories (`theories.py`): su(2) with $\mathbf2$; $\mathbf3$; $\mathbf2\oplus\mathbf2\oplus\mathbf3$; $\mathbf3^{\oplus3}$;
  su(3) with $\mathbf3\oplus\bar{\mathbf3}$; $\mathbf8$; $\mathbf8\oplus\mathbf3\oplus\bar{\mathbf3}$; $\mathbf3^{\oplus3}\oplus\bar{\mathbf3}^{\oplus3}$;
  u(1) with charges $(1,-1,0)$; su(2)⊕u(1) with $\mathbf2_{+1}\oplus\mathbf2_{-1}\oplus\mathbf1_0$. All anomaly-free (checked), Jacobi
  and representation property to $10^{-15}$, $\bar W$ a random complex combination of all invariant cubics (null space of the
  invariance equations; 0–3 per theory).

## 3. Checks

**(a) Stage 24 (planar $\mathfrak{gl}(N)$, one adjoint, $\bar W=\frac{\bar y}3{\rm tr}\bar\phi^3$).** `planar_check.py` → `planar_check.json`.
Exact finite-$N$ numerics, no planar approximation by hand: the general chain (one chain order) is contracted into the open product
$(X_0\cdots X_n)_{ij}$ for $N=3,4,5,6$; the coefficients of $(EE')_{ij}$ and $(E'E)_{ij}$ are isolated with elementary-matrix probes and
fitted by polynomials in $N$ (residual $2\cdot10^{-14}$); the $N^n$ coefficient is the planar density. Result: with the letter map
below, **all 16 one-loop words and all 64 two-loop words × 16 outputs × ($g^3$ and $g^2\bar y$ parts) agree with
`qn_closed.json`/`s2_results.json`, max deviation $4\cdot10^{-16}$ (n=1) and $3.3\cdot10^{-15}$ (n=2)**; 20 nonzero words; the
reversed structure $(E'E)$ with $E$ at $\zeta$ has zero planar part.
Letter map (Hermitian-basis matrices $X=X^AT_A$, $\kappa=\delta$): $c_{24}=ic$, $\mathfrak f_{24}=\hat f/2$, $\bar\phi_{24}=\bar\phi$,
$\Psi_{24}=\hat\psi_+$, $g_{24}=g$, $\bar y_{24}=\bar y$ (one of 8 equivalent branches, §3a′), and $(N/16\pi^2)^n\hat B_n=(N/32\pi^2)^n\times$(planar coefficient), i.e. per-loop
factor $\kappa=+\frac12$. **Sign per loop (stated explicitly, see §3a′).**

**(a′) The per-loop sign relative to the Stage 23/24 engine.** Requested statement (coordinator; cf. `stage31/oneloop/README.md`, which finds $s_1^{\rm article}=-s_1^{\rm engine}$, open).
The tree-level Stage 24 matrices $S_X$ are invariant under $(\Psi,\mathfrak f,\bar y)\to u(\Psi,\mathfrak f,\bar y)$ ($u\neq0$) and under
$(c,\mathfrak f,g)\to-(c,\mathfrak f,g)$, so they fix the letter identification only up to these. `planar_check.py` enumerates every
identification that reproduces all 16 one-loop words exactly: there are 8 (`"all exact identifications"` in `planar_check.json`),
$\lambda_c=\pm i$ ($g_{24}=\pm g$) times $\Psi_{24}=u\hat\psi$, $\mathfrak f_{24}=u\hat f/2$, $\bar y_{24}=u\bar y$ with per-loop factor
$\kappa=\frac1{2u}$, $u\in\{1,-1,i,-i\}$ (search grid). Hence, explicitly:
* with $\Psi_{24}=+\hat\psi_+$, $\mathfrak f_{24}=+\hat f/2$, $\bar y_{24}=+\bar y$: $Q_n^{\rm article}=Q_n^{\rm engine}$ (per loop $+$);
* with $\Psi_{24}=-\hat\psi_+$, $\mathfrak f_{24}=-\hat f/2$, $\bar y_{24}=-\bar y$: $Q_n^{\rm article}=(-1)^nQ_n^{\rm engine}$
  (the branch matching the sign $s_1^{\rm article}=-s_1^{\rm engine}$ derived in `stage31/oneloop`);
* **for $n=2$ the factor is $+1$ in every branch**: all 8 identifications give the same two-loop agreement ($3.3\cdot10^{-15}$ on all
  64 words). So $Q_2^{\rm article}=Q_2^{\rm engine}$ irrespective of the open one-loop sign. Structurally: $B_2=SMSMS$ is odd in $S$
  (fixed by the article's tree-level $s_0$) and even in $M$, so the overall sign of the one-loop pairing (the only place where an
  engine/article per-loop sign can enter) cancels at two loops; $Q_1=SMS$ is odd in $M$ and carries it. The tree data alone cannot
  decide $u=\pm1$; it is the sign convention of the engine's $\Psi=\psi_++i\sqrt2\bar F^\ddagger$ and $\mathfrak f$ relative to the
  article's $\hat\psi_+=\psi_+-i\sqrt2\bar F^\ddagger$ and $\hat f$, which this folder does not settle.
* The ch08 benchmark basis $(c,\mathfrak f:=\frac i2\hat f,\bar\phi,\hat\psi_+)$ is examined in §8 (follow-up 3): it is consistent in a
  uniform orthonormal Hermitian matrix basis; the 8 branches above are those that reproduce the Stage 24 matrices $S_X$ literally.

**(b) ${\rm tr}(\mathfrak f\mathfrak f\mathfrak f)$.** Word `b b b` of (a): $(c,\mathfrak f)$: $+g^3$, $(\mathfrak f,c)$: $-g^3$, i.e.
$s_2{\rm tr}(\cdots\mathfrak f\mathfrak f\mathfrak f\cdots)|_{3\to2}=(N/16\pi^2)^2\frac{g^3}{24}\epsilon(u,v)^2[c(p_1)\mathfrak f(p_2)-\mathfrak f(p_1)c(p_2)]$
per face, the DR value of `stage26/twoloop` (also $\pm\sqrt2g^3$ on $(\bar\phi,\Psi)$, $(\Psi,\bar\phi)$ = `stage31/twoloop`).
General closed form (Example 1, §4): on $h^{ABC}\hat f_A\hat f_B\hat f_C$ with any symmetric invariant $h$, the gauge outputs cancel
identically for every compact $\mathfrak g$ (the adjoint is real, $h^{ABC}{\rm ad}_A{\rm ad}_B{\rm ad}_C=0$), so for a closed single
trace the per-face $c\mathfrak f-\mathfrak fc$ sum to zero, consistently.

**(c) $W$, masses and linear terms of $\bar W$ drop out.** Proved: (i) $W(\phi)$ is absent from the twisted action; its fields are
contractible and every $W$-dependent counterterm lies in the contractible part (article ch06, charge $\chi$ argument). (ii) Every
nonzero $Q_n$ graph of a theory with $\deg\bar W\le3$, massless or massive, is a fan (published Thm 2.x(i)); a fan vertex has
exactly three legs (spoke + two chain/output legs), so only the bilinear part of $s_0X$ enters ($S_X$); the mass and linear terms
give the linear and constant parts of $s_0\hat\psi$, i.e. 2- and 1-valent vertices, which a fan cannot contain. Independently: a 1- or
2-valent vertex lowers the number of output letters below two, all edge currents are then parallel to one external momentum, and
the $2n$-form of the kernel vanishes. In the formula: $S$ contains no $y$, $\bar m$, $\bar l$.

**(d) Coupling structures.** Only $g^3$ (25 networks) and $g^2\bar W$ (10 networks, exactly one $\bar W$); no $g\bar W^2$, $\bar W^3$,
$W$, $\bar W^*$, mass. Proof: matter number ($\gamma=\bar\phi:+1$, $\beta\sim\hat\psi:-1$, $c,b:0$) is conserved by every $S$ entry and by
$M$ except the $\bar W$ entry, which raises it by 3; inputs carry $\ge-3$, two outputs $\le+2$, so at most one $\bar W$ vertex at
$n=2$ (at most $\lfloor(n+3)/3\rfloor$ in general); every other vertex carries one $g$. Tensor structures: $g^3$:
$CCC$ (gauge outputs from $\hat f\hat f\hat f$, $c\hat f\hat f$), $CCt$, $Ctt$, $ttt$; $g^2\bar W$: $\bar W tt$ and $C\bar W t$
(table). Nonzero only if $\ge2$ of the 3 letters are antifield letters $\hat f,\hat\psi$ ($s_n=0$ for $n>\#(b,\beta)$).

**(e) Rule-level checks.** `q2_operator.py`: the full $\frac12$-sum over ordered triples equals twice the sum over one orientation
per chain, on all 64 letter types with random coefficient tensors and random derivative patterns ($\le2$ per letter) — this tests
the Koszul signs, the graded symmetry of $S$, the antisymmetry of $M$ and the reversal symmetry of $R_2$ together:
max deviation $9.9\cdot10^{-16}$ (su(2) $\mathbf2\mathbf2\mathbf3$), $8.9\cdot10^{-16}$ (su(3) $\mathbf8\mathbf3\bar{\mathbf3}$), $4.4\cdot10^{-16}$ (su(2)⊕u(1)). Every output of the examples is $SU(2)_-$-covariant (component check of the unique invariant
$D^{(k)}[E,E']=(\partial_{a_1\cdots a_k}E)(\partial^{a_1\cdots a_k}E')$, $\le10^{-14}$).

**(f) The cell.** `region.py` → `region.json`: the published current-division coordinates (2.8)–(2.10) at $n=2$ map onto $R_2$ with
Jacobian exactly $r_1r_2r_4$ = the published density (so the published measure is the flat $d^2\alpha d^2\beta$), the image satisfies
the chamber inequalities, $\mu_1=r_2r_4(1-r_1)>0$, $\mu_2=r_1r_2(1-r_3-r_4)>0$, volume $1/24$; the published Taylor coefficients
$c^{(2)}$ (eq-sum-N4-coeff), summed over the $r_{11}/r_{12}$ split, equal the $R_2$ moments on all 70 partitions of order $\le4$.

## 4. $Q_2$ on operators: worked examples (units $(32\pi^2)^{-2}$; general formulas, verified on benchmarks)

$D^{(k)}[E,E']:=(\nabla_{a_1}\cdots\nabla_{a_k}E)(\nabla^{a_1}\cdots\nabla^{a_k}E')$ (symmetrized). On an $SU(2)_-$-invariant 3-letter
word with $2m$ derivatives the output is always a multiple of $D^{(m+2)}$. $T(R)\kappa_{AB}={\rm tr}_R t_At_B$, $C_2(R)=\kappa^{AB}t_At_B$.
All in `q2_operator_examples.json`.

1. **Pure-gauge word, order 0** (benchmark su(3), $h=d$): for any symmetric invariant $h$,
   $Q_2[h^{ABC}\hat f_A\hat f_B\hat f_C]=-8\sqrt2\,g^3\,(h^{ABC}t_At_Bt_C)^L{}_M\,D^{(2)}[\bar\phi_L,\hat\psi^M]$; the $c\hat f$ outputs cancel.
   Pure SYM or adjoint matter: $Q_2=0$; $\mathbf3\oplus\bar{\mathbf3}$: $\propto$ cubic Casimir, opposite on $\mathbf3$ and $\bar{\mathbf3}$.
   Numerics: gauge part $3\cdot10^{-15}$, matter part vs formula $4\cdot10^{-14}$ (su(3) with $\mathbf8$, $\mathbf8\oplus\mathbf3\oplus\bar{\mathbf3}$,
   $\mathbf3\oplus\bar{\mathbf3}$, $\mathbf3^3\oplus\bar{\mathbf3}^3$).
2. **Matter word with $\bar\phi$ and $\hat\psi$.** $Q_2[\hat f_A\bar\phi_I(t^A)^I{}_J\hat\psi^J]=0$ at order 0 for semisimple $\mathfrak g$
   (only $(c,c)$ outputs, which need an antisymmetric invariant; numerically $\le10^{-16}$ on all 8 theories incl. u(1), su(2)⊕u(1)).
3. **Word with derivatives.** $Q_2[\hat f_A(\nabla_{+\dot a}\bar\phi_I)(t^A)^I{}_J(\nabla_+^{\dot a}\hat\psi^J)]
   =\frac{\sqrt2g^3}{27}\Big[\sum_sT(R_s)C_2(R_s)-T(R)C_2(\mathfrak g)\Big]\kappa_{DE}D^{(3)}[c^D,c^E]
   =\frac{4\sqrt2g^3}{27}[\dots]\,\kappa_{DE}(\nabla_{(a}\nabla_b\bar\lambda_{c)}{}^D)(\nabla^{(a}\nabla^b\bar\lambda^{c)E})$ for simple $\mathfrak g$
   (block-diagonal for products). Derivation: three chains with weights $\int\mu_{12}=\frac1{216}$, $\int\mu_{02}=\frac1{108}$,
   $-\int\mu_{12}$; colour by $\sum_At_At_Dt_A=t_D(C_2(R)-\frac12C_2(\mathfrak g))$. Numerics $\le4\cdot10^{-16}$ on su(2) ($\mathbf2$,
   $\mathbf3$, $\mathbf2\mathbf2\mathbf3$), su(3) ($\mathbf3\bar{\mathbf3}$, $\mathbf8\mathbf3\bar{\mathbf3}$, $\mathbf3^3\bar{\mathbf3}^3$), u(1).
   Vanishes for adjoint matter.
4. **Pure-gauge words with derivatives vanish at the first order:** $Q_2[C_{ABC}\hat f^A(\nabla_a\hat f^B)(\nabla^a\hat f^C)]=0$ and
   $Q_2[C_{ABC}\hat f^A(\nabla_a\hat f^B)\bar\lambda^{aC}]=0$ ($\le10^{-14}$), because the colour factor is ${\rm sign}(\sigma)\times$const
   and $\int_{R_2}(\mu_{01}-\mu_{02}+\mu_{12})=0$.
5. **Four-letter pure-gauge word with a spectator, order 0:** $Q_2[(\kappa^{AB}\hat f_A\hat f_B)^2]=g^3\big[-\frac{40}{3}C_2(\mathfrak g)\,C^E{}_{XD}\,
   D^{(2)}[c^D,\hat f_E]\,\hat f^X-32\sqrt2\big((C_2(R)-\tfrac16C_2(\mathfrak g))t_X\big)^L{}_M D^{(2)}[\bar\phi_L,\hat\psi^M]\hat f^X\big]$
   (from $\sum_A{\rm ad}_A{\rm ad}_A=-C_2$, $\sum_A{\rm ad}_A{\rm ad}_X{\rm ad}_A=-\frac12C_2{\rm ad}_X$); numerics $\le10^{-13}$ on su(2), su(3),
   su(2)⊕u(1) with several $\mathcal R$.

## 6. $Q_2$ on gauge-invariant operators that are not BPS words (follow-up 2)

Operators $\mathcal P$ built from physical fields and covariant derivatives but containing $\psi_-$, $\phi$, $F$, $\bar F$, $D$, $\lambda_\pm$,
$\bar\psi$, $V_\pm$ or $\nabla_{-\dot a}$ are not words in $(c,\bar\phi,\hat\psi_+,\hat f,\bar\lambda;\nabla_{+\dot a})$, and the fan formula of §1 does not
apply to them directly. What applies is Theorem thm:physical-shortcut(1) (ch07), whose hypotheses (gauge-invariant local composites of
physical fields and covariant derivatives, finite-dimensional $2(\Delta_{\rm can}+J_L)$ eigenspaces, quantum action principle) cover them:
$$\hat s^{\rm phys}\mathcal P=\iota_{\infty,\hbar}\,\hat s^{\rm hol}(\bar W(\hbar))\,\mathcal T_{{\rm twist},\hbar}\mathcal P+\hat s^{\rm phys}P_{{\rm ac},\infty,\hbar}\hat s^{\rm phys}\mathcal P .$$
**Adapted scheme.** After the source precomposition of Proposition prop:connection(2) (the twist-adapted prescription,
$\mathcal T_{{\rm twist},\hbar}\,dZ_{S_{\rm int}}=\pi_\infty$) and with $\bar W(\hbar)=\bar W$ (thm:ct-independence), $\mathcal T=\pi_\infty$. Since
$(\iota_\infty,\pi_\infty,P_{{\rm ac},\infty})$ is a strong deformation retraction ($\pi_\infty P_{{\rm ac},\infty}=0$), $\pi_\infty\iota^{\rm HPL}_{\infty,\hbar}=\mathrm{id}$ and the
normalization in eq:matched-qsection is trivial: $\iota_{\infty,\hbar}=\big(\mathrm{id}+P_{{\rm ac},\infty}(\hat s-s)\big)^{-1}\iota_\infty=\iota_\infty+\hbar\iota^{(1)}+\hbar^2\iota^{(2)}+\cdots$,
$\iota^{(1)}=-P_{{\rm ac},\infty}s_1\iota_\infty$, $\iota^{(2)}=-P_{{\rm ac},\infty}s_2\iota_\infty+P_{{\rm ac},\infty}s_1P_{{\rm ac},\infty}s_1\iota_\infty$ ($s_n$ the physical
coefficients in this scheme). The $\hbar^2$ coefficient is
$$s_2\mathcal P=\underbrace{\iota_\infty\,s_2^{\rm hol}\,\pi_\infty\mathcal P}_{\text{fan (\S1) on the holomorphic image}}+\iota^{(1)}s_1^{\rm hol}\pi_\infty\mathcal P+\iota^{(2)}s_{\rm hol}\pi_\infty\mathcal P
+\big[\hat s P_{{\rm ac},\infty,\hbar}\hat s\,\mathcal P\big]_{\hbar^2}.$$
**What it carries.**
* *The only genuinely two-loop holomorphic input is the fan acting on $\pi_\infty\mathcal P$.* The other terms are lifts by physical tree
  graphs with contact lines ($P_{{\rm ac},\infty}$) composed with lower-order $s_k$, and an $\hat s$-exact term.
* *Words with a kernel letter carry no BPS information.* $\pi_\infty$ is multiplicative with $\pi_\infty\phi=\pi_\infty\psi_-=\pi_\infty V_{+\dot a}=0$
  (prop:bps-letter-dict), so if $\mathcal P$ contains $\phi$, $\psi_-$ or a bare $V_+$ then $\pi_\infty\mathcal P=0$ and
  $\hat s\mathcal P=\hat s\big(P_{{\rm ac},\infty,\hbar}\hat s\mathcal P\big)$, $\mathcal P=(\hat sP_{{\rm ac},\infty,\hbar}+P_{{\rm ac},\infty,\hbar}\hat s)\mathcal P$: $\mathcal P$ lies in a
  quantum-acyclic pair, $Q_2\mathcal P$ (indeed every $Q_n\mathcal P$) is exact, and its representative is the physical-graph quantity
  $[\hat sP_{{\rm ac},\infty,\hbar}\hat s\mathcal P]_{\hbar^2}$; it is scheme data, not protected data.
* *Letters with a nonzero image outside the BPS letters.* $\pi$ sends $\bar F,\bar\psi,D,V_-,\lambda_-$ and the antifields to higher form
  components $\gamma^{(1,2)},\beta^{(1,2)},c^{(1,2)},b^{(1,2)}$ (eq:pi-explicit), $\pi_\infty$ adds contact trees (e.g. through
  $P_{{\rm ac},0}F=\frac13\bar F^\ddagger-\frac{i\sqrt2}3\psi_+$, $P_{{\rm ac},0}D=-\lambda_+$), and $\pi_\infty\nabla_{-\dot a}=\partial_{-\dot a}\pi_\infty$ is an antiholomorphic
  derivative. The holomorphic complex retracts classically onto zero-form letters with $\partial_+$ (the pairs $(\partial_-X^{(0)},X^{(1)})$, ... are
  $\bar\partial$-acyclic), so $\pi_\infty\mathcal P$ is $s_{\rm hol}$-cohomologous to a BPS word $\rho(\mathcal P)$ when it is closed. On the pages
  (thm:obs(1), $\Phi_r[\mathcal P]=[\pi_\infty\mathcal P]$): $d_2[\mathcal P]=\Phi_2^{-1}\,d_2^{\rm hol}[\rho(\mathcal P)]$, where $d_2^{\rm hol}[x]=[s_2^{\rm hol}x+s_1^{\rm hol}y]$
  with $s_{\rm hol}y=-s_1^{\rm hol}x$ (zig-zag), and $s_2^{\rm hol}$ is the fan of §1. So on cohomology the non-BPS letters enter only
  through $[\pi_\infty\mathcal P]$.
* *What is not universal.* The letter-grading rigidity (prop:letter-grading-invariance) uses $\Delta+J_L=\#{\rm letters}+\frac12\#\partial_+$, true
  only for BPS letters ($\phi,\psi_-$: $\Delta+J_L=1$; $F,D$: 2; $\nabla_-$: $\frac12$). For non-BPS $\mathcal P$ the representative $s_2\mathcal P$
  depends on the scheme and on representative choices (Card (b), eq:prescription-conj); only the page data are invariant. The fan
  formula of §1 was not evaluated on holomorphic letters of positive form degree or with $\partial_-$; on such letters the
  form-degree count $2V=E+1$ changes and other graphs may contribute (not computed here).

## 7. Closure $Q^2=0$ through order $\hbar^2$ (follow-up 1)

`closure.py` → `closure.json` (log `closure_all.log`). In the twisted letters of the adapted scheme, with general tensors,
$Q=Q_0+\hbar Q_1+\hbar^2Q_2$ is applied to words with a **random coefficient tensor** $h$ (the identities are linear in $h$) and random
holomorphic derivative counts, and the graded compositions are summed and brought to canonical form (letters sorted with Koszul
signs, graded symmetrization over identical letters):
$$\hbar^0:\ Q_0Q_0,\qquad \hbar^1:\ Q_0Q_1+Q_1Q_0,\qquad \hbar^2:\ Q_0Q_2+Q_2Q_0+Q_1Q_1 .$$
$Q_0$ is the graded derivation $X\mapsto\frac12S_{EU}EU$ (Leibniz on $\partial_+$; optionally the mass and linear parts of $\bar W$),
$Q_1$ the one-loop kernel ($2\to2$, $\frac12\sum$ over ordered pairs, cell $R_1=\{\alpha_0\ge\beta_0\}$), $Q_2$ the fan of §1. Nothing else.
Residuals are relative to the largest of the individual terms (absolute when all terms vanish).

| set | theory | words × patterns | $\hbar^0$ (abs) | $\hbar^1$ (rel) | $\hbar^2$ (rel) | $\hbar^2$ term scale |
|---|---|---|---|---|---|---|
| (a) all 64 triples, derivatives ≤0/1/2 per letter | su(2) $\mathbf2\mathbf2\mathbf3$ | 192 | $2.3\cdot10^{-14}$ | $1.7\cdot10^{-15}$ | $2.2\cdot10^{-15}$ | 4.7 |
| | su(3) $\mathbf3\bar{\mathbf3}$ | 192 | $1.9\cdot10^{-14}$ | $1.9\cdot10^{-15}$ | $2.2\cdot10^{-15}$ | 3.3 |
| | su(2)⊕u(1) $\mathbf2_{+1}\mathbf2_{-1}\mathbf1_0$ | 192 | $5.9\cdot10^{-14}$ | $7.2\cdot10^{-15}$ | $1.5\cdot10^{-14}$ | 2.7 |
| (a′) 16 random triples, ≤0/1 | su(3) $\mathbf8\mathbf3\bar{\mathbf3}$ | 32 | skipped (memory) | $1.6\cdot10^{-15}$ | $2.9\cdot10^{-15}$ | 3.4 |
| (b) 62 four-letter words, ≤0/1 | su(2) $\mathbf2\mathbf2\mathbf3$ | 124 | $1.1\cdot10^{-14}$ | $1.7\cdot10^{-15}$ | $2.9\cdot10^{-15}$ | 9.9 |
| | su(3) $\mathbf3\bar{\mathbf3}$ | 124 | $8.7\cdot10^{-15}$ | $2.0\cdot10^{-15}$ | $2.8\cdot10^{-15}$ | 8.5 |
| | su(2)⊕u(1) | 124 | $2.2\cdot10^{-14}$ | $7.9\cdot10^{-15}$ | $2.1\cdot10^{-14}$ | 4.2 |
| (c) massive: mass (+ linear) terms of $\bar W$ in $Q_0$, 64 triples, ≤0/1 | su(3) $\mathbf3\bar{\mathbf3}$ (mass) | 128 | $4.0\cdot10^{-15}$ | $1.5\cdot10^{-15}$ | $1.8\cdot10^{-15}$ | 3.3 |
| | su(2)⊕u(1) (mass + linear) | 128 | $3.9\cdot10^{-14}$ | $6.8\cdot10^{-15}$ | $2.0\cdot10^{-14}$ | 2.6 |
| | u(1) $(1,-1,0)$ (mass + linear) | 128 | $4.4\cdot10^{-15}$ | $1.0\cdot10^{-15}$ | $7.4\cdot10^{-15}$ | 0.51 |
| control: anomalous | su(3) $\mathbf3$ ($\kappa^{\mathcal R}\ne0$) | 2- and 3-letter, ≤0/1 | — | **0.61** | **1.18** | — |
| | u(1) $(1,1,-1)$ ($\sum q^3=1$) | idem | — | **2.0** | $2\cdot10^{-15}$ | — |
| negative controls (su(2) $\mathbf2\mathbf2\mathbf3$, 64 triples) | $Q_2$ without the $\frac12$ | 128 | | | **0.55** | |
| | $Q_2$ with all Koszul signs $+1$ | 128 | | | **1.9** | |
| | $Q_2$ with $E$ at $\zeta'$, $E'$ at $\zeta$ | 128 | | | **1.8** | |

**Conclusions.**
* $Q^2=0$ holds through $\hbar^2$ to rounding, on all 64 ordered triples, on 62 four-letter words (disjoint pairs for $Q_1Q_1$,
  spectators for $Q_0Q_2$, $Q_2Q_0$), at derivative order 0 and with derivatives, on su(2), su(3), su(2)⊕u(1), u(1) with reducible
  anomaly-free $\mathcal R$ and random invariant $\bar W$. The fan alone closes: no letter-preserving ($2\to2$ at two loops) or
  letter-raising piece is required in the adapted scheme (closure cannot exclude an extra $Q$-closed piece, which would be a
  redefinition), and the $\frac12$, the Koszul signs, the orientation of the chain ($E$ at
  $\zeta$), the $R_1$/$R_2$ moments and the relative normalization $(32\pi^2)^{-1}$ vs $(32\pi^2)^{-2}$ with one pairing $M$ are all
  consistent. The negative controls (the same check with one deliberate error in $Q_2$) fail at order one. The closure is
  insensitive to the overall sign of $M$ ($Q_1^2$ and $Q_2$ are even in $M$), i.e. to the open per-loop sign of §3a′.
* With the mass and linear terms of $\bar W$ in $Q_0$ (and $Q_1$, $Q_2$ unchanged) the closure still holds at every order: an independent
  confirmation of check (c) — if masses entered $Q_2$, $\{Q_0^{\rm mass},Q_2\}$ would not cancel.
* **Anomaly control.** For anomalous matter (su(3) with one $\mathbf3$; u(1) with charges $(1,1,-1)$) the $\hbar^1$ identity
  $\{Q_0,Q_1\}=0$ fails at order one, as it must: the cubic anomaly obstructs the one-loop closure. The check therefore sees the
  hypothesis $\kappa^{\mathcal R}_{(ABC)}=0$ of the task.

## 8. The ch08 benchmark basis (follow-up 3)

**Where.** `article_rewrite/ch08_foundations.tex`, Example ex:benchmark-fan-chain: l.697 states the letter basis
$(\ghc,\ \ff:=\frac{\ii}{2}\fhat,\ \bar\phi,\ \hat\psi_+)$ and $\Wb=\frac{\bar y}3\tr\bar\phi^3$; l.698–703 eq:qn-matrix-chain with $(N/16\pi^2)^n$;
l.704 "$(S_X)_{EU}$ encodes the tree-level $Q_0X$" and $M_{\ghc\ff}=-M_{\ff\ghc}=-\ii$, $M_{\bar\phi\hat\psi_+}=-M_{\hat\psi_+\bar\phi}=-\frac{\ii}{\sqrt2}$, and
"its explicit evaluation confirms eq:qn-matrix-chain through $n=6$".
The example does not say in which matrix basis the four letters are written ($X=X^AT_A$ with $T_A$ Hermitian or anti-Hermitian,
and the trace normalization), and it does not list the $S_X$.

**Test** (`planar_check.py`, `benchmark_basis_test`, key "ch08 benchmark basis ..." in `planar_check.json`). All four letters are
written in one basis $T'_A=\zeta T_A$ ($T_A$ orthonormal Hermitian, ${\rm tr}\,T_AT_B=\delta_{AB}$): $c=\zeta c_H$, $\ff=\frac i2\zeta\hat f_H$,
$\bar\phi=\zeta\bar\phi_H$, $\hat\psi=\zeta\hat\psi_H$, $\Wb=\frac{\bar y}3\tr\bar\phi^3$ in that basis; $S_X$ is computed from $Q_0$ in these
letters; $M$ and $(N/16\pi^2)^n$ as stated; the result is compared with the general formula's exact planar coefficient on all
16 + 64 words, every output, both coupling parts. Result: $\zeta=1$ (orthonormal **Hermitian** basis): max deviation $8.9\cdot10^{-16}$ ($n=1$) and $2.7\cdot10^{-15}$ ($n=2$) — the example is exact
as stated. $\zeta=i$ (anti-Hermitian basis $iT_A$): $n=1$ is off by an overall sign (exact with an extra $(-1)^n$, i.e. $M\to-M$),
$n=2$ is exact.

**Verdict.** Not a genuine inconsistency. The provisional remark of the first report came from matching to the Stage 24 matrices $S_X$
literally: Stage 24 writes $(c_{24},\mathfrak f_{24},\bar\phi_{24},\Psi_{24})=(ic,\hat f/2,\bar\phi,\hat\psi_+)$ (Hermitian basis; $S_c=-g$),
an equivalent letter basis with the same products $\lambda_c\lambda_{\mathfrak f}$ and $\lambda_{\bar\phi}\lambda_\Psi$, hence the same $M$ and the same $Q_n$.
The example leaves the matrix basis implicit, and its $M$ is right only for Hermitian generators: in the anti-Hermitian basis that
gl(N) physics often uses, the stated $M$ gives $Q_1$ with the wrong sign (two loops unaffected).

**Proposed minimal correction (not applied; the article is not edited).** In l.697, after "in the letter basis
$(\ghc,\ff:=\frac{\ii}{2}\fhat,\bar{\phi},\hat{\psi}_+)$", add: "with every letter written as $X=X^AT_A$ for an orthonormal basis of
Hermitian generators, $\tr(T_AT_B)=\delta_{AB}$". Optional sentence after l.704: "In the anti-Hermitian basis $iT_A$ the pairing
changes sign; Stage 24 uses the equivalent letters $(\ii\ghc,\frac12\fhat,\bar\phi,\hat\psi_+)$, in which $S_{\ghc}=-g$, with the same $M$." 

## 9. Proved / computed / open

* **Cited (proved elsewhere):** fan classification incl. massive (published Thm 2.x, Cor. b-00247; article prop:sn-fan, cor:physn);
  flat measure on $R_n$ (prop:sn-fan); physical = holomorphic in the adapted scheme and covariantization
  (prop:connection, thm:obs, thm:ct-independence); scheme independence of the $3\to2$ part (prop:letter-grading-invariance).
* **Proved here:** coupling classification (d); drop-out of $W$, masses, linear terms (c, using the published classification);
  $R_2$ Jacobian/chamber/volume (exact sympy); one-loop identity $S MS$ = eq:all-16-general network by network (symbolic).
* **Computed (numeric, $\sim10^{-14}$):** the four pairing constants; $B_2$ networks vs engine on 10 theories; Stage 24 on all
  words; reversal symmetry; examples; the closure $Q^2=0$ through $\hbar^2$ with general tensors (§7), including massive $\bar W$,
  four-letter words, negative controls and anomalous controls; the ch08 benchmark basis (§8).
* **Stated from the article's theorems:** $Q_2$ on non-BPS gauge-invariant operators (§6), via thm:physical-shortcut(1), thm:obs,
  prop:connection(2) (the HPL expansion of $\iota_{\infty,\hbar}$ in the adapted scheme assumes the side condition
  $\pi_\infty P_{{\rm ac},\infty}=0$ of the strong deformation retraction).
* **Open / not done:** an independent non-planar two-loop *graph* check (the closure §7 is a strong consistency test of the
  non-planar tensors, but not a graph computation; Stage 24/26 and `stage31/twoloop` are planar); parts of $Q_2$ other than $3\to2$ in
  non-adapted schemes; the holomorphic $Q_n$ on letters of positive form degree or with $\partial_-$ (needed to evaluate §6 beyond its
  cohomological content).

## Files

| file | content |
|---|---|
| `theories.py` | Lie data, representations, invariant cubics, test theories, $\mathfrak{gl}(N)$ benchmark |
| `chain.py` | numeric $S$, $M$, chain $B_n$, dictionary, eq:all-16-general as arrays |
| `check_n1.py` → `check_n1.json` | Step 1: fit and check of $M$ |
| `symbolic.py` → `q2_table.json`, `q2_general_table.tex` | $B_1$, $B_2$ as tensor networks, verification, LaTeX |
| `planar_check.py` → `planar_check.json` | check (a) and the per-loop sign enumeration |
| `region.py` → `region.json` | $R_2$, moments, published coefficients |
| `q2_operator.py` → `q2_operator_examples.json` | $Q_2$ on arbitrary words, reversal check, examples (`python3 q2_operator.py [reversal] [examples]`) |
| `closure.py` → `closure.json`, `closure_all.log` | §7: $Q^2=0$ through $\hbar^2$ (`python3 closure.py triples triples_big quads mass anomalous controls`) |
| `closure_all_previous_run.log` | an earlier full run (same residuals; peak 2.56 GB before the streaming fix, see Memory) |

Memory: every script is one process. Peaks (`/usr/bin/time -l`): `planar_check.py` 0.14 GB (~110 s), `q2_operator.py` 0.4–1.2 GB,
`closure.py` 0.92 GB (full run, 407 s). **Rule violations (reported):** two earlier `closure.py` runs exceeded the 2 GB cap — 4.1 GB (the first
combined run, which also contained su(3) $\mathbf8\oplus\mathbf3\oplus\bar{\mathbf3}$) and 2.56 GB (`closure_all_previous_run.log`); the cause
was materializing every raw term of $Q_0Q_0$, $Q_1Q_0$ (five- and four-letter arrays) before canonicalization. Fixed by streaming
each composition into one sorted accumulator and dropping the chain cache above 100 MB; the residuals are unchanged.
